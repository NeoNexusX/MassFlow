"""Loess smoothing of evenly spaced samples.

The method is described in W. S. Cleveland, "Robust Locally Weighted Regression and
Smoothing Scatterplots", Journal of the American Statistical Association 74 (1979), 829-836.
"""

import numpy as np
from numba import njit

# Lines are fitted at about this many places per spectrum and joined in between.
_FITS_PER_SPECTRUM = 100
# A line is not continued farther than this many standard deviations from its samples.
_MAX_DEVIATIONS = 3.0


@njit(cache=True)
def _fill_closeness(closeness: np.ndarray, reach: int) -> None:
    """Store the tricube weight of a sample for every distance from 0 to ``reach``."""
    for distance in range(reach + 1):
        closeness[distance] = (1.0 - (distance / reach) ** 3) ** 3


@njit(cache=True)
def _line_value_jit(
    values: np.ndarray,
    trust: np.ndarray,
    closeness: np.ndarray,
    start: int,
    stop: int,
    position: int,
) -> float:
    """Fit a line to ``values[start:stop]`` and return its height at ``position``.

    Every sample counts by its closeness to ``position`` times its trust.
    """
    total = mean_offset = mean_value = 0.0
    for i in range(start, stop):
        weight = closeness[abs(i - position)] * trust[i]
        total += weight
        mean_offset += weight * (i - position)
        mean_value += weight * values[i]
    if total <= 0.0:
        return values[position]
    mean_offset /= total
    mean_value /= total

    spread = covariance = 0.0
    for i in range(start, stop):
        weight = closeness[abs(i - position)] * trust[i]
        offset = i - position - mean_offset
        spread += weight * offset * offset
        covariance += weight * offset * (values[i] - mean_value)
    if mean_offset**2 * total >= _MAX_DEVIATIONS**2 * spread:
        return mean_value
    return mean_value - mean_offset * covariance / spread


@njit(cache=True)
def loess_jit(values: np.ndarray, span: float, rounds: int) -> np.ndarray:
    """Return the loess curve through evenly spaced ``values``.

    ``span`` is the share of all samples that each line is fitted to. After the first
    fit, ``rounds`` more follow, each with less trust in the samples that were far off.
    """
    n = values.size
    if n < 3:
        return values.astype(np.float64)

    # The small term absorbs rounding errors in products such as 0.29 * 100.
    window = min(n, max(3, int(span * n + 1e-9)))
    stride = max(1, (n - 1) // _FITS_PER_SPECTRUM)
    curve = np.empty(n, dtype=np.float64)
    trust = np.ones(n, dtype=np.float64)
    closeness = np.empty(n, dtype=np.float64)
    rounding_error = 1e-10 * np.max(np.abs(values))

    for turn in range(rounds + 1):
        reach = 0
        previous = 0
        for step in range((n - 2) // stride + 2):
            position = min(step * stride, n - 1)
            start = min(max(position - window // 2, 0), n - window)
            stop = start + window
            if max(position - start, stop - 1 - position) != reach:
                reach = max(position - start, stop - 1 - position)
                _fill_closeness(closeness, reach)
            curve[position] = _line_value_jit(values, trust, closeness, start, stop, position)
            for i in range(previous + 1, position):
                share = (i - previous) / (position - previous)
                curve[i] = curve[previous] + share * (curve[position] - curve[previous])
            previous = position

        if turn == rounds:
            break
        misfit = np.abs(values - curve)
        limit = 6.0 * np.median(misfit)
        if limit <= rounding_error:
            break
        for i in range(n):
            ratio = misfit[i] / limit
            trust[i] = (1.0 - ratio * ratio) ** 2 if ratio < 1.0 else 0.0

    return curve
