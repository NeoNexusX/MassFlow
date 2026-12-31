from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from numba import jit, prange

from massflow.preprocess.numba.extrema_numba import (
    find_apexes_jit,
    measure_prominence_jit,
    peak_foot_jit,
)
from massflow.tools.funs import lengths_to_offsets
from massflow.tools.logger import get_logger

logger = get_logger("massflow.peak_pick_numba")


@jit(nopython=True, cache=True, fastmath=True)
def _integrate_jit(
    mz: NDArray[np.float64],
    signal: NDArray[np.float64],
    first: int,
    last: int,
) -> float:
    """Return the area under the straight lines that join samples ``first`` to ``last``."""
    area = 0.0
    for i in range(first, last):
        area += 0.5 * (signal[i] + signal[i + 1]) * (mz[i + 1] - mz[i])
    return area


# fastmath=False: see extrema_numba.
@jit(nopython=True, cache=True, fastmath=False)
def _exceeds_noise_jit(height: float, noise: float, min_snr: float) -> bool:
    """Tell whether a peak is at least ``min_snr`` times as high as the noise.

    Without any noise every positive peak qualifies. An undefined noise level or ratio
    disqualifies the peak.
    """
    if noise == 0.0:
        return height > 0.0
    if not (np.isfinite(noise) and noise > 0.0):
        return False
    ratio = height / noise
    return np.isfinite(ratio) and ratio >= min_snr


@jit(nopython=True, cache=True, fastmath=False)
def _detect_peaks_jit(
    signal: NDArray[np.float64],
    noise: NDArray[np.float64],
    width: int,
    check_prominence: bool,
    min_prominence: float,
    check_height: bool,
    min_height_ratio: float,
    check_snr: bool,
    min_snr: float,
) -> NDArray[np.int64]:
    """Return the positions of the peaks of one spectrum that meet all criteria in use.

    Relative heights refer to the tallest peak that is prominent enough. ``noise`` has
    one level per sample and is only read if ``check_snr`` is set.
    """
    apexes = find_apexes_jit(signal, width)
    selected = np.ones(apexes.size, dtype=np.bool_)

    if check_prominence:
        rises = measure_prominence_jit(signal, apexes)
        for i in range(apexes.size):
            selected[i] = np.isfinite(rises[i]) and not rises[i] < min_prominence

    if check_height:
        tallest = 0.0
        for i in range(apexes.size):
            if selected[i]:
                tallest = max(tallest, signal[apexes[i]])
        for i in range(apexes.size):
            # Without a positive peak there is nothing to compare with.
            if tallest <= 0.0 or signal[apexes[i]] / tallest < min_height_ratio:
                selected[i] = False

    if check_snr:
        for i in range(apexes.size):
            if selected[i]:
                selected[i] = _exceeds_noise_jit(signal[apexes[i]], noise[apexes[i]], min_snr)

    return apexes[selected]


@jit(nopython=True, cache=True, parallel=True)
def peak_pick_flat_parallel_core_jit(
    mz_arr: NDArray[np.float64],
    intensity_arr: NDArray[np.float64],
    lengths_arr: NDArray[np.uint32],
    width: int,
    check_prominence: bool,
    min_prominence: float,
    check_height: bool,
    min_height_ratio: float,
    check_snr: bool,
    min_snr: float,
    return_area: bool,
    is_shared_mz: bool,
    noise_arr: NDArray[np.float64],
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.uint32]]:
    """
    Core parallel routine: detect/filter peaks for each spectrum and write
    results into compact output arrays.
    """
    n_spectra = lengths_arr.size
    input_offsets = lengths_to_offsets(lengths_arr)
    total_input = int(input_offsets[n_spectra])

    out_lengths = np.zeros(n_spectra, dtype=np.uint32)
    # 第一遍检测时把每条谱的峰索引写进按上界（每谱点数）预分配的缓冲区，
    # 第二遍直接读缓存索引，不再重复局部极大值/prominence/SNR 检测。
    # 索引是谱内位置（< 谱长），int32 足够，比 int64 省一半瞬时内存。
    peak_indices = np.empty(total_input, dtype=np.int32)

    for s in prange(n_spectra):  # pylint: disable=not-an-iterable
        start = int(input_offsets[s])
        end = int(input_offsets[s + 1])
        if end <= start:
            continue

        seg = intensity_arr[start:end]
        noise_seg = noise_arr[start:end] if check_snr else np.empty(0, dtype=np.float64)
        peaks = _detect_peaks_jit(
            signal=seg,
            noise=noise_seg,
            width=width,
            check_prominence=check_prominence,
            min_prominence=min_prominence,
            check_height=check_height,
            min_height_ratio=min_height_ratio,
            check_snr=check_snr,
            min_snr=min_snr,
        )
        out_lengths[s] = np.uint32(peaks.size)
        if peaks.size > 0:
            peak_indices[start:start + peaks.size] = peaks

    output_offsets = lengths_to_offsets(out_lengths)
    total_output = int(output_offsets[n_spectra])

    out_mz = np.empty(total_output, dtype=np.float64)
    out_values = np.empty(total_output, dtype=np.float64)

    for s in prange(n_spectra):  # pylint: disable=not-an-iterable
        in_start = int(input_offsets[s])
        in_end = int(input_offsets[s + 1])
        if in_end <= in_start:
            continue

        out_start = int(output_offsets[s])
        out_end = int(output_offsets[s + 1])
        if out_end <= out_start:
            continue

        segment = intensity_arr[in_start:in_end]
        if is_shared_mz:
            # continuous: all spectra in a batch share the same m/z axis.
            mz_segment = mz_arr[: (in_end - in_start)]
        else:
            # processed: each spectrum has its own m/z slice in the flat buffer.
            mz_segment = mz_arr[in_start:in_end]

        # 峰索引来自第一遍的缓存，本遍只做写出。
        n_out = out_end - out_start
        peaks = peak_indices[in_start:in_start + n_out]

        for i in range(peaks.size):
            p = int(peaks[i])
            out_idx = out_start + i
            out_mz[out_idx] = mz_segment[p]
            if return_area:
                left = peak_foot_jit(segment, p, -1)
                right = peak_foot_jit(segment, p, 1)
                out_values[out_idx] = _integrate_jit(mz_segment, segment, left, right)
            else:
                out_values[out_idx] = segment[p]

    return out_mz, out_values, out_lengths
