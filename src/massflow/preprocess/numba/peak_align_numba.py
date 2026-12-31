"""Kernels that build a shared reference m/z axis and align spectra to it.

Peaks are gathered on a fine grid, neighbouring grid points are joined into reference
peaks, and every spectrum is matched to the result.

Distances between m/z values are in Da, or fractions of the observed m/z where
``relative`` is set.
"""

import numpy as np
from numpy.typing import NDArray
from numba import jit, prange

from massflow.tools.funs import lengths_to_offsets

# Values that are no further apart than this are equal up to rounding.
_ROUNDING = 2.0**-52


@jit(nopython=True, cache=True)
def mz_gap_jit(observed: float, other: float, relative: bool) -> float:
    """Return how far ``other`` is from an ``observed`` m/z.

    A relative distance from an m/z of zero is undefined (NaN).
    """
    gap = abs(observed - other)
    if relative:
        gap = gap / abs(observed) if observed != 0 else np.nan
    return gap


# ---------------------------------------------------------------------------
# Matching spectra to the reference axis
# ---------------------------------------------------------------------------


@jit(nopython=True, cache=True)
def _first_above_jit(values: NDArray[np.float64], limit: float, start: int) -> int:
    """Return the first position from ``start`` on whose value exceeds ``limit``.

    ``values`` is ascending. The stride doubles until it passes ``limit`` and the last
    stretch is bisected, so the cost depends on the distance covered, not on the size
    of ``values``.
    """
    low = start
    high = start
    stride = 1
    while high < values.size and values[high] <= limit:
        low = high + 1
        high += stride
        stride *= 2

    high = min(high, values.size)
    while low < high:
        middle = (low + high) // 2
        if values[middle] <= limit:
            low = middle + 1
        else:
            high = middle
    return low


@jit(nopython=True, cache=True)
def align_spectrum_jit(
    mz_list: NDArray[np.float64],
    intensity: NDArray,
    reference: NDArray[np.float64],
    tolerance: float,
    relative: bool,
    aligned: NDArray,
) -> None:
    """Write to ``aligned`` the intensity of the peak nearest to each reference position.

    ``mz_list`` and ``reference`` are ascending. Positions with no peak within
    ``tolerance`` keep their value; of two equally close peaks the lower one is used.

    Two consecutive peaks enclose a run of reference positions, and only they can be
    nearest to it. The lower peak fills the run from the left and the upper peak from the
    right, until a position is out of tolerance or closer to the other peak. The rest
    of the run is never visited, which keeps sparse spectra cheap on a long reference.
    """
    n_peak = mz_list.size
    while n_peak > 0 and np.isnan(mz_list[n_peak - 1]):
        n_peak -= 1

    run_start = 0
    for upper in range(n_peak + 1):
        lower = upper - 1
        if upper < n_peak:
            run_end = _first_above_jit(reference, mz_list[upper], run_start)
        else:
            run_end = reference.size

        filled = run_start
        if lower >= 0:
            while (
                filled < run_end
                and mz_gap_jit(mz_list[lower], reference[filled], relative) <= tolerance
            ):
                aligned[filled] = intensity[lower]
                filled += 1

        if upper < n_peak:
            for i in range(run_end - 1, run_start - 1, -1):
                gap = mz_gap_jit(mz_list[upper], reference[i], relative)
                if not gap <= tolerance:
                    break
                if i < filled and gap >= mz_gap_jit(
                    mz_list[lower], reference[i], relative
                ):
                    break
                aligned[i] = intensity[upper]

        run_start = run_end


@jit(nopython=True, cache=True, parallel=True)
def align_spectra_flat_parallel_jit(
    mz_data: NDArray[np.float64],
    intensity_flat: NDArray,
    lengths: NDArray[np.uint32],
    reference: NDArray[np.float64],
    tolerance: float,
    relative: bool,
    is_shared_mz: bool,
) -> NDArray:
    """Align a flat batch of spectra in parallel, one output row per spectrum."""
    offsets = lengths_to_offsets(lengths)
    aligned = np.zeros((lengths.size, reference.size), dtype=intensity_flat.dtype)

    for s in prange(lengths.size):  # pylint: disable=not-an-iterable
        start = offsets[s]
        end = offsets[s + 1]
        if is_shared_mz:
            mz_list = mz_data[: end - start]
        else:
            mz_list = mz_data[start:end]
        align_spectrum_jit(
            mz_list, intensity_flat[start:end], reference, tolerance, relative, aligned[s]
        )

    return aligned


# ---------------------------------------------------------------------------
# Building the reference axis
# ---------------------------------------------------------------------------


@jit(nopython=True, cache=True)
def _scan_axis_jit(
    mz: NDArray[np.float64], relative: bool
) -> tuple[bool, int, float, float, float]:
    """Return (is ascending, finite count, first, last, smallest gap) in one pass."""
    count = 0
    first = np.nan
    last = np.nan
    smallest = np.inf
    for i in range(mz.size):
        value = np.float64(mz[i])
        if not np.isfinite(value):
            continue
        if count == 0:
            first = value
        else:
            if value < last:
                return False, 0, np.nan, np.nan, np.nan
            gap = value - last
            if relative:
                midpoint = 0.5 * (value + last)
                gap = abs(gap / midpoint) if midpoint != 0.0 else 0.0
            if _ROUNDING < gap < smallest:
                smallest = gap
        last = value
        count += 1

    if smallest == np.inf:
        smallest = np.nan
    return True, count, first, last, smallest


@jit(nopython=True, cache=True)
def measure_axis_jit(
    mz: NDArray[np.float64], relative: bool
) -> tuple[int, float, float, float]:
    """Return (finite count, lowest, highest, smallest gap) of one m/z axis.

    The gap is the smallest distance between two neighbouring values that are not equal
    up to rounding; relative ones refer to their midpoint. Undefined entries are NaN.
    Only an axis that turns out not to be ascending is sorted.
    """
    ascending, count, low, high, gap = _scan_axis_jit(mz, relative)
    if not ascending:
        _, count, low, high, gap = _scan_axis_jit(np.sort(mz), relative)
    return count, low, high, gap


@jit(nopython=True, cache=True, parallel=True)
def measure_axes_flat_parallel_jit(
    mz_flat: NDArray[np.float64],
    lengths: NDArray[np.uint32],
    relative: bool,
) -> tuple[float, float, NDArray[np.float64]]:
    """Return the m/z range of a batch and the smallest gap of each spectrum.

    Spectra with fewer than two finite m/z values have a NaN gap and do not count for the
    range, which is (inf, -inf) if there are no others.
    """
    offsets = lengths_to_offsets(lengths)
    gaps = np.full(lengths.size, np.nan, dtype=np.float64)
    lowest = np.inf
    highest = -np.inf

    for s in prange(lengths.size):  # pylint: disable=not-an-iterable
        count, low, high, gap = measure_axis_jit(
            mz_flat[offsets[s] : offsets[s + 1]], relative
        )
        if count > 1:
            lowest = min(lowest, low)
            highest = max(highest, high)
            gaps[s] = gap

    return lowest, highest, gaps


@jit(nopython=True, cache=True)
def _assign_spectrum_to_grid_jit(
    mz: NDArray[np.float64],
    grid: NDArray[np.float64],
    tolerance: float,
    relative: bool,
    bins: NDArray[np.int64],
) -> None:
    """Fill ``bins`` for one spectrum; see ``assign_to_grid_flat_parallel_jit``."""
    ascending = True
    for i in range(1, mz.size):
        if not mz[i] >= mz[i - 1]:
            ascending = False
            break
    order = np.empty(0, dtype=np.int64)
    if not ascending:
        order = np.argsort(mz)

    n_grid = grid.size
    origin = np.log(grid[0]) if relative else grid[0]
    extent = (np.log(grid[-1]) if relative else grid[-1]) - origin
    per_unit = (n_grid - 1) / extent if extent > 0.0 else 0.0

    winner = -1  # peak that currently represents bin `winner_bin`
    winner_bin = -1
    winner_gap = np.inf
    for t in range(mz.size):
        i = t if ascending else order[t]
        value = np.float64(mz[i])
        bins[i] = -1
        if not np.isfinite(value) or (relative and value <= 0.0):
            continue

        # The even spacing gives the position directly, up to rounding.
        estimate = ((np.log(value) if relative else value) - origin) * per_unit
        above = 0
        if estimate >= n_grid:
            above = n_grid
        elif estimate > 0.0:
            above = int(estimate)
        while above > 0 and grid[above - 1] >= value:
            above -= 1
        while above < n_grid and grid[above] < value:
            above += 1

        best = -1
        best_gap = np.inf
        for candidate in (above - 1, above):
            if 0 <= candidate < n_grid:
                gap = mz_gap_jit(value, grid[candidate], relative)
                if gap <= tolerance and gap < best_gap:
                    best = candidate
                    best_gap = gap
        if best < 0:
            continue

        if best == winner_bin:
            if best_gap > winner_gap or (best_gap == winner_gap and i > winner):
                continue
            bins[winner] = -1
        bins[i] = best
        winner = i
        winner_bin = best
        winner_gap = best_gap


@jit(nopython=True, cache=True, parallel=True)
def assign_to_grid_flat_parallel_jit(
    mz_flat: NDArray[np.float64],
    lengths: NDArray[np.uint32],
    grid: NDArray[np.float64],
    tolerance: float,
    relative: bool,
) -> NDArray[np.int64]:
    """Return the grid position that each peak stands for, or -1.

    A peak belongs to its nearest grid point if that is within ``tolerance``. Each
    spectrum counts at most once per grid point, through its closest peak (the first one
    if several are equally close); its other peaks there get -1.

    ``grid`` must be geometric for ``relative`` distances and evenly spaced otherwise.
    Positions are then computed instead of searched for, and the neighbouring grid
    points are compared exactly, so rounding cannot change the result.
    """
    offsets = lengths_to_offsets(lengths)
    bins = np.full(mz_flat.size, -1, dtype=np.int64)
    if grid.size == 0:
        return bins

    for s in prange(lengths.size):  # pylint: disable=not-an-iterable
        start = offsets[s]
        end = offsets[s + 1]
        _assign_spectrum_to_grid_jit(
            mz_flat[start:end], grid, tolerance, relative, bins[start:end]
        )

    return bins


@jit(nopython=True, cache=True)
def add_to_grid_jit(
    mz_flat: NDArray[np.float64],
    bins: NDArray[np.int64],
    repeats: int,
    mz_sums: NDArray[np.float64],
    counts: NDArray[np.int64],
) -> None:
    """Add each assigned peak ``repeats`` times to the m/z sum and count of its grid point.

    Runs serially so that the floating-point sums do not depend on the thread count.
    """
    for i in range(bins.size):
        target = bins[i]
        if target >= 0:
            mz_sums[target] += mz_flat[i] * repeats
            counts[target] += repeats


@jit(nopython=True, cache=True)
def join_close_peaks_jit(
    mz: NDArray[np.float64],
    support: NDArray[np.int64],
    tolerance: float,
    relative: bool,
) -> tuple[NDArray[np.float64], NDArray[np.int64]]:
    """Join runs of close peaks into reference peaks.

    A peak continues the current run if it lies within ``tolerance`` of the peak before
    it. A run is cut where the support rises again after a fall, so that two well
    supported peaks stay apart. NaN entries belong to no run.

    Args:
        mz: Ascending peak positions.
        support: Number of spectra behind each peak, at least one.

    Returns:
        The support-weighted mean m/z and the total support of each run.
    """
    position = np.zeros(mz.size, dtype=np.float64)
    total = np.zeros(mz.size, dtype=np.int64)
    run = -1
    falling = False
    for i in range(mz.size):
        if np.isnan(mz[i]):
            continue
        # The gap to a NaN neighbour is NaN, which is never within tolerance.
        continues = i > 0 and mz_gap_jit(mz[i], mz[i - 1], relative) <= tolerance
        if continues and support[i] > support[i - 1]:
            continues = not falling
        elif continues and support[i] < support[i - 1]:
            falling = True
        if not continues:
            run += 1
            falling = False
        position[run] += support[i] * mz[i]
        total[run] += support[i]

    n_runs = run + 1
    return position[:n_runs] / total[:n_runs], total[:n_runs].copy()
