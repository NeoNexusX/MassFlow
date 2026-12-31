"""Local extrema and peak shape kernels shared by peak picking and baseline correction."""

import numpy as np
from numba import jit

# Inner functions inherit fastmath from the function that has them compiled first, unless
# they set it themselves. It would drop the NaN and infinity checks these kernels rely on.


@jit(nopython=True, cache=True, fastmath=False)
def find_apexes_jit(signal: np.ndarray, width: int) -> np.ndarray:
    """Return the positions of samples that top a window of ``width`` samples.

    With ``r = width // 2``, a finite sample qualifies when it is higher than every
    finite sample among the ``r`` before it, not lower than any finite sample among
    the ``r`` after it, and strictly higher than at least one of them. A plateau
    therefore reports its first sample. The outer ``r`` samples never qualify.

    The scan climbs: the candidate jumps to the next higher sample until one stays
    unbeaten for ``r`` samples. Only then is the part of its left side that the
    climb did not cover checked, and the scan resumes past its right side. The work
    is linear in ``signal.size`` for any width.
    """
    n = signal.size
    r = width // 2
    if r < 1 or n <= 2 * r:
        return np.empty(0, dtype=np.int64)

    # Two apexes are always more than r samples apart.
    apexes = np.empty(n // (r + 1) + 1, dtype=np.int64)
    found = 0
    i = r
    climbed_from = r  # finite samples in [climbed_from, i) are all lower than sample i
    while i < n - r:
        top = signal[i]
        if not np.isfinite(top):
            i += 1
            climbed_from = i
            continue

        after = i + r + 1
        j = i + 1
        while j < after and not (signal[j] > top and np.isfinite(signal[j])):
            j += 1
        if j < after:
            i = j
            continue

        unbeaten = True
        for k in range(i - r, climbed_from):
            if signal[k] >= top and np.isfinite(signal[k]):
                unbeaten = False
                break
        if unbeaten:
            for k in range(i - r, after):
                if signal[k] < top and np.isfinite(signal[k]):
                    apexes[found] = i
                    found += 1
                    break

        i = after
        climbed_from = after

    return apexes[:found]


@jit(nopython=True, cache=True, fastmath=False)
def _lowest_before_higher_jit(
    signal: np.ndarray, apexes: np.ndarray, step: int
) -> np.ndarray:
    """Return, per apex, the lowest sample between it and the nearest higher sample.

    ``step`` is 1 to look at the samples before each apex and -1 for those after it.
    A stack keeps the samples that nothing has exceeded yet, each with the lowest
    value it covers, so all apexes are answered in one pass.
    """
    n = signal.size
    m = apexes.size
    lowest = np.full(m, np.nan, dtype=signal.dtype)
    stack_value = np.empty(n, dtype=signal.dtype)
    stack_lowest = np.empty(n, dtype=signal.dtype)
    depth = 0

    i = 0 if step > 0 else n - 1
    k = 0 if step > 0 else m - 1
    while 0 <= k < m and 0 <= i < n:
        value = signal[i]
        if not np.isnan(value):
            low = value
            while depth > 0 and stack_value[depth - 1] <= value:
                depth -= 1
                if stack_lowest[depth] < low:
                    low = stack_lowest[depth]
            stack_value[depth] = value
            stack_lowest[depth] = low
            depth += 1
            if i == apexes[k]:
                lowest[k] = low
        if i == apexes[k]:
            k += step
        i += step

    return lowest


@jit(nopython=True, cache=True, fastmath=False)
def measure_prominence_jit(signal: np.ndarray, apexes: np.ndarray) -> np.ndarray:
    """Return the prominence of each peak: its height above the higher valley beside it.

    A valley is the lowest sample on one side before the signal exceeds the apex.
    ``apexes`` must be ascending positions of non-NaN samples. NaN samples are ignored.
    """
    before = _lowest_before_higher_jit(signal, apexes, 1)
    after = _lowest_before_higher_jit(signal, apexes, -1)
    heights = np.empty(apexes.size, dtype=np.float64)
    for i in range(apexes.size):
        heights[i] = signal[apexes[i]] - max(before[i], after[i])
    return heights


@jit(nopython=True, cache=True, fastmath=False)
def peak_foot_jit(signal: np.ndarray, apex: int, step: int) -> int:
    """Walk downhill from ``apex`` (``step`` -1: left, 1: right) to the foot of the peak.

    The walk ends where the signal starts to rise again; before it has fallen below the
    apex for the first time, a rise is ignored. A bump one sample wide does not end the
    walk, provided the sample behind the bump is lower than the foot so far.
    """
    n = signal.size
    foot = apex
    i = apex + step
    while 0 <= i < n:
        if signal[i] < signal[foot]:
            foot = i
        elif signal[i] > signal[foot] and foot != apex:
            behind = i + step
            is_narrow_bump = (
                i == foot + step and 0 <= behind < n and signal[behind] < signal[foot]
            )
            if not is_narrow_bump:
                break
            foot = behind
            i = behind
        i += step
    return foot
