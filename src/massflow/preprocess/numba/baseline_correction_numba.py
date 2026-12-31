"""Baseline estimation by joining local extrema (LocMin) or by iterative clipping (SNIP)."""

import numpy as np
from numba import njit, prange
from massflow.preprocess.numba.extrema_numba import find_apexes_jit
from massflow.preprocess.numba.loess_numba import loess_jit
from massflow.tools import lengths_to_offsets, prepare_flat_inputs

@njit(cache=True)
def _median_of_finite(values: np.ndarray) -> float:
    """Return median of finite entries; fallback to 0.0 when no finite value exists."""
    n = values.size
    finite_count = 0
    for i in range(n):
        if np.isfinite(values[i]):
            finite_count += 1

    if finite_count == 0:
        return 0.0

    finite_vals = np.empty(finite_count, dtype=np.float64)
    k = 0
    for i in range(n):
        v = values[i]
        if np.isfinite(v):
            finite_vals[k] = v
            k += 1

    med = np.median(finite_vals)
    if not np.isfinite(med):
        return 0.0
    return med


@njit(cache=True)
def _constant_extrema_baseline(y: np.ndarray, use_maxima: bool) -> np.ndarray:
    """Build constant baseline using finite extrema with robust fallback."""
    n = y.size
    out = np.empty(n, dtype=np.float64)
    if n == 0:
        return out

    has_finite = False
    val = 0.0
    for i in range(n):
        yi = y[i]
        if np.isfinite(yi):
            if not has_finite:
                val = yi
                has_finite = True
            elif use_maxima and yi > val:
                val = yi
            elif (not use_maxima) and yi < val:
                val = yi

    if not has_finite or (not np.isfinite(val)):
        val = 0.0

    for i in range(n):
        out[i] = val
    return out


@njit(cache=True)
def baseline_locmin_core(
    intensity: np.ndarray,
    width: int,
    use_maxima: bool,
    apply_loess: bool,
    span: float,
    rounds: int,
) -> np.ndarray:
    """Single-spectrum locmin core. Computes one pixel spectrum baseline in float64."""
    n = intensity.size
    if n == 0:
        return np.empty(0, dtype=np.float64)
    if n < 3:
        return _constant_extrema_baseline(intensity, use_maxima)

    med = _median_of_finite(intensity)
    y_filled = np.empty(n, dtype=np.float64)
    for i in range(n):
        yi = intensity[i]
        y_filled[i] = yi if np.isfinite(yi) else med

    # Join the local extrema, and both ends of the spectrum, with straight lines.
    width_eff = 3 if width < 3 else int(width)
    anchors = find_apexes_jit(y_filled if use_maxima else -y_filled, width_eff)

    baseline = np.empty(n, dtype=np.float64)
    left = 0
    for k in range(anchors.size + 1):
        right = anchors[k] if k < anchors.size else n - 1
        y_left = y_filled[left]
        slope = (y_filled[right] - y_left) / float(right - left)
        for i in range(left, right + 1):
            baseline[i] = y_left + slope * float(i - left)
        left = right

    if apply_loess:
        baseline = loess_jit(baseline, span, rounds)

    return baseline


@njit(parallel=True, cache=True)
def _baseline_locmin_jit(
    flat: np.ndarray,
    lengths: np.ndarray,
    width: int,
    use_maxima: bool,
    apply_loess: bool,
    span: float,
    rounds: int,
) -> np.ndarray:
    """Flat batch entry. Dispatch each pixel spectrum to baseline_locmin_core in parallel."""
    out = np.empty(flat.size, dtype=np.float64)
    offsets = lengths_to_offsets(lengths)

    for idx in prange(lengths.size):  # pylint: disable=not-an-iterable
        start = offsets[idx]
        end = offsets[idx + 1]
        if end <= start:
            continue
        out[start:end] = baseline_locmin_core(
            flat[start:end],
            width,
            use_maxima,
            apply_loess,
            span,
            rounds,
        )

    return out

@njit(cache=True, fastmath=True)
def _clip_peaks_jit(intensity: np.ndarray, max_reach: int, widest_first: bool) -> np.ndarray:
    """Level the peaks of one spectrum until only its baseline is left (SNIP).

    Each round compares every sample with the two samples ``reach`` positions away and
    lowers it to their average if it is higher. One round runs per reach from 1 to
    ``max_reach``, which must be less than half the spectrum length.
    """
    level = intensity.copy()
    lowered = np.empty_like(level)
    for turn in range(max_reach):
        reach = max_reach - turn if widest_first else turn + 1
        n_inner = level.size - 2 * reach
        for i in range(n_inner):
            sample = level[i + reach]
            average = 0.5 * (level[i] + level[i + 2 * reach])
            lowered[i] = sample if sample <= average else average
        level[reach : reach + n_inner] = lowered[:n_inner]
    return level


@njit(parallel=True, cache=True, fastmath=True)
def baseline_snip_jit(
    flat: np.ndarray,
    lengths: np.ndarray,
    max_reach: int,
    widest_first: bool,
) -> np.ndarray:
    """Parallel SNIP dispatcher for flat spectra; short spectra limit ``max_reach``."""
    out = np.empty(flat.size, dtype=np.float64)
    offsets = lengths_to_offsets(lengths)

    for idx in prange(lengths.size):  # pylint: disable=not-an-iterable
        start = offsets[idx]
        end = offsets[idx + 1]
        seg_len = end - start

        if seg_len <= 0:
            continue
        if seg_len < 3:
            out[start:end] = flat[start:end]
            continue

        reach = min(max_reach, (seg_len - 1) // 2)
        out[start:end] = _clip_peaks_jit(flat[start:end], reach, widest_first)

    return out


# ==================== Flat numba wrappers ====================


def baseline_snip_numba(
    intensity: np.ndarray,
    lengths: np.ndarray | None = None,
    m: int | None = 100,
    decreasing: bool = True,
) -> np.ndarray:
    """Compute the SNIP baseline for a 1D spectrum.

    Args:
        intensity: 1D intensity array.
        m: Largest distance, in samples, between a sample and the two it is compared
            with. Defaults to 100; every spectrum limits it to half its own length.
        decreasing: Whether to go from the largest distance to the smallest.

    Returns:
        Baseline with the data type of ``intensity``.
    """

    if not isinstance(intensity, np.ndarray) or intensity.ndim != 1:
        raise ValueError("intensity must be a 1D numpy array")

    target_dtype = intensity.dtype
    _, intensity_arr, lengths_arr = prepare_flat_inputs(None, intensity, lengths)

    if lengths_arr.ndim != 1:
        raise ValueError("lengths must be a 1D array")
    if lengths_arr.size == 0:
        return np.array([], dtype=target_dtype)

    lengths_i64 = np.ascontiguousarray(lengths_arr.astype(np.int64, copy=False))
    if np.any(lengths_i64 < 0):
        raise ValueError("lengths must contain non-negative integers")

    total_len = int(lengths_i64.sum())
    if total_len != int(intensity_arr.size):
        raise ValueError("sum(lengths) must equal intensity.size")

    n = int(intensity_arr.size)
    if n == 0:
        return np.array([], dtype=target_dtype)

    if m is not None and m < 1:
        raise ValueError("m must be a positive integer for SNIP baseline")

    # The default does not depend on the batch composition (BUG-08);
    # baseline_snip_jit limits it per spectrum.
    max_reach = 100 if m is None else int(m)

    xi = np.asarray(intensity_arr, dtype=np.float64)
    xi = np.ascontiguousarray(xi)

    baseline = baseline_snip_jit(xi, lengths_i64, max_reach, decreasing)
    return baseline.astype(target_dtype, copy=False)


def baseline_locmin_numba(
    intensity: np.ndarray,
    lengths: np.ndarray | None = None,
    width: int = 5,
    upper: bool = False,
    span: float = 0.1,
    niter: int = 15,
    smooth: str | None = None,
) -> np.ndarray:
    """
    Flat locmin baseline wrapper with basic validation and dtype-preserving output.
    """

    if not isinstance(intensity, np.ndarray) or intensity.ndim != 1:
        raise ValueError("intensity must be a 1D numpy array")

    width_i = int(width)
    apply_loess = False
    if width_i < 3:
        raise ValueError("width must be >= 3")
    if smooth is not None:
        smooth_kind = (smooth or "none").strip().lower()
        if smooth_kind not in {"none", "loess"}:
            raise ValueError("locmin_numba only supports smooth='none' or 'loess'")
        apply_loess = smooth_kind == "loess"

    if apply_loess:
        if (not np.isfinite(span)) or (span <= 0.0) or (span > 1.0):
            raise ValueError("span must be finite and in (0, 1] when smooth='loess'")
        if (not isinstance(niter, (int, np.integer))) or int(niter) < 0:
            raise ValueError("niter must be an integer >= 0")

    iter_i = int(niter)
    target_dtype = intensity.dtype
    _, intensity_arr, lengths_arr = prepare_flat_inputs(None, intensity, lengths)

    if lengths_arr.size == 0:
        return np.array([], dtype=target_dtype)

    lengths_i64 = np.ascontiguousarray(lengths_arr.astype(np.int64, copy=False))

    total_len = int(lengths_i64.sum())
    if total_len != int(intensity_arr.size):
        raise ValueError("sum(lengths) must equal intensity.size")

    xi = np.ascontiguousarray(intensity_arr.astype(np.float64, copy=False))
    baseline64 = _baseline_locmin_jit(
        xi,
        lengths_i64,
        width_i,
        bool(upper),
        apply_loess,
        float(span),
        iter_i,
    )

    return baseline64.astype(target_dtype, copy=False)
