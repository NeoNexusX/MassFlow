"""Numba-accelerated helpers for noise estimation."""
import numpy as np
from numba import njit, prange

from massflow.tools.funs import prepare_flat_inputs, lengths_to_offsets
from massflow.preprocess.helper.noise_reduction_helper import smoother


@njit(cache=True)
def _finite_compact_numba(data: np.ndarray) -> np.ndarray:
    """Return original data when no NaN, else return NaN-filtered float64 values."""
    n = data.size
    count = 0
    for i in range(n):
        v = data[i]
        if not np.isnan(v):
            count += 1

    if count == n:
        return data

    out = np.empty(count, dtype=np.float64)
    j = 0
    for i in range(n):
        v = data[i]
        if not np.isnan(v):
            out[j] = float(v)
            j += 1
    return out


@njit(cache=True)
def _nanmean_numba(data: np.ndarray) -> float:
    vals = _finite_compact_numba(data)
    n_vals = vals.size
    if n_vals == 0:
        return np.nan
    return np.sum(vals) / n_vals


@njit(cache=True)
def _nanstd_numba(data: np.ndarray) -> float:
    vals = _finite_compact_numba(data)
    n_vals = vals.size
    if n_vals <= 1:
        return np.nan
    mu = np.sum(vals) / n_vals
    s = 0.0
    for i in range(n_vals):
        d = vals[i] - mu
        s += d * d
    return np.sqrt(s / (n_vals - 1))


@njit(cache=True)
def _nanmedian_numba(data: np.ndarray) -> float:
    vals = _finite_compact_numba(data)
    if vals.size == 0:
        return np.nan
    vals_sorted = np.sort(vals)
    m = vals_sorted.size
    mid = m // 2
    if m % 2 == 1:
        return vals_sorted[mid]
    return 0.5 * (vals_sorted[mid - 1] + vals_sorted[mid])


@njit(cache=True)
def _nanquantile_numba(data: np.ndarray, q: float) -> float:
    """Linear-interpolated quantile over finite values."""
    vals = _finite_compact_numba(data)
    n = vals.size
    if n == 0:
        return np.nan

    if q <= 0.0:
        return np.min(vals)
    if q >= 1.0:
        return np.max(vals)

    vals_sorted = np.sort(vals)
    pos = (n - 1) * q
    lo = int(np.floor(pos))
    hi = int(np.ceil(pos))
    if lo == hi:
        return vals_sorted[lo]
    w = pos - lo
    return vals_sorted[lo] * (1.0 - w) + vals_sorted[hi] * w


@njit(cache=True)
def _mad_numba(data: np.ndarray) -> float:
    vals = _finite_compact_numba(data)
    if vals.size == 0:
        return np.nan

    med = _nanmedian_numba(vals)
    if np.isnan(med):
        return np.nan
    dev = np.empty(vals.size, dtype=np.float64)
    for i in range(vals.size):
        dev[i] = abs(vals[i] - med)
    return 1.4826 * _nanmedian_numba(dev)


@njit(cache=True)
def _mean_distance_numba(data: np.ndarray, center: float) -> float:
    """Return the average distance of the samples from ``center``."""
    vals = _finite_compact_numba(data)
    if vals.size == 0:
        return np.nan

    total = 0.0
    for i in range(vals.size):
        total += abs(vals[i] - center)
    return total / vals.size


@njit(cache=True)
def _spread_numba(residuals: np.ndarray, method_code: int) -> float:
    """Return the standard deviation (code 0), scaled MAD (1) or 95% quantile (2)."""
    if method_code == 0:
        return _nanstd_numba(residuals)
    if method_code == 1:
        return _mad_numba(residuals)
    return _nanquantile_numba(residuals, 0.95)


@njit(cache=True)
def split_into_bins_numba(
    data: np.ndarray,
    n_bins: int,
    overlap: float = 0.5,
) -> np.ndarray:
    """Divide ``data`` into bins and return one (start, stop) row for each.

    Bins have equal widths and share the fraction ``overlap`` with the next one.
    """
    n = data.size
    if n == 0:
        return np.empty((0, 2), dtype=np.int64)
    n_bins = min(max(n_bins, 1), n)
    if overlap < 0.0 or overlap >= 0.99:
        overlap = 0.5

    if overlap > 0.0:
        # Every bin brings some data of its own, the last one also what it would share.
        own = 1.0 - overlap
        width = n / (n_bins * own + overlap)
        positions = np.arange(n_bins) * (width * own)
        starts = np.floor(positions).astype(np.int64)
        stops = np.ceil(positions + width).astype(np.int64)
    else:
        edges = np.floor(np.linspace(0.0, float(n), n_bins + 1)).astype(np.int64)
        starts = edges[:-1]
        stops = edges[1:]

    bins = np.empty((n_bins, 2), dtype=np.int64)
    bins[:, 0] = np.clip(starts, 0, n - 1)
    bins[:, 1] = np.clip(stops, 1, n)
    return bins


@njit(cache=True)
def _compress_midpoints_numba(midpoints: np.ndarray, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Sort by x and merge duplicated x by averaging y."""
    n = midpoints.size
    if n == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)

    order = np.argsort(midpoints)
    xs = np.empty(n, dtype=np.float64)
    ys = np.empty(n, dtype=np.float64)
    for i in range(n):
        idx = int(order[i])
        xs[i] = midpoints[idx]
        ys[i] = values[idx]

    out_x = np.empty(n, dtype=np.float64)
    out_y = np.empty(n, dtype=np.float64)

    out_n = 0
    cur_x = xs[0]
    sum_y = ys[0]
    cnt = 1

    for i in range(1, n):
        if xs[i] == cur_x:
            sum_y += ys[i]
            cnt += 1
        else:
            out_x[out_n] = cur_x
            out_y[out_n] = sum_y / cnt
            out_n += 1
            cur_x = xs[i]
            sum_y = ys[i]
            cnt = 1

    out_x[out_n] = cur_x
    out_y[out_n] = sum_y / cnt
    out_n += 1
    return out_x[:out_n], out_y[:out_n]


@njit(cache=True)
def _lagrange_eval_numba(xp: np.ndarray, yp: np.ndarray, xq: float) -> float:
    m = xp.size
    out = 0.0
    for i in range(m):
        term = yp[i]
        xi = xp[i]
        for j in range(m):
            if j != i:
                denom = xi - xp[j]
                if denom == 0.0:
                    return np.nan
                term *= (xq - xp[j]) / denom
        out += term
    return out


@njit(cache=True)
def _local_poly_interp_numba(x: np.ndarray, y: np.ndarray, xq: np.ndarray, k: int) -> np.ndarray:
    """Evaluate interpolating local polynomial of degree k on query points."""
    n = x.size
    out = np.empty(xq.size, dtype=np.float64)

    if n == 0:
        out[:] = np.nan
        return out
    if n == 1:
        out[:] = y[0]
        return out

    degree = k
    if degree < 1:
        degree = 1
    if degree > n - 1:
        degree = n - 1
    span = degree + 1

    for qi in range(xq.size):
        xv = xq[qi]

        # insertion index in sorted x
        pos = n
        for p in range(n):
            if x[p] >= xv:
                pos = p
                break

        left = pos - span // 2
        if left < 0:
            left = 0
        if left > n - span:
            left = n - span

        xp = x[left:left + span]
        yp = y[left:left + span]
        out[qi] = _lagrange_eval_numba(xp, yp, xv)

    return out


@njit(cache=True)
def _interpolate_levels_numba(
    centers: np.ndarray, levels: np.ndarray, size: int, max_degree: int = 3
) -> np.ndarray:
    """Return one level per sample from the levels at the bin centers."""
    xk, yk = _compress_midpoints_numba(centers, levels)
    if xk.size == 0:
        return np.zeros(size, dtype=np.float64)
    if xk.size == 1:
        return np.full(size, yk[0], dtype=np.float64)

    degree = max(1, min(max_degree, xk.size - 1))
    return _local_poly_interp_numba(xk, yk, np.arange(size, dtype=np.float64), degree)


@njit(cache=True)
def _noise_curve_numba(
    data: np.ndarray,
    n_bins: int,
    overlap: float,
    method_code: int,
) -> np.ndarray:
    """Return one noise level per sample from the levels of several bins.

    ``data`` holds the residuals, or the signal itself for method code 3. That method
    compares the signal in a bin with the average slope in the matching bin of slopes.
    """
    bins = split_into_bins_numba(data, n_bins, overlap)
    slopes = np.diff(data) if method_code == 3 else data[:0]
    slope_bins = split_into_bins_numba(slopes, n_bins, overlap)
    if method_code == 3:
        bins = bins[: slope_bins.shape[0]]

    centers = np.empty(bins.shape[0], dtype=np.float64)
    levels = np.empty(bins.shape[0], dtype=np.float64)
    for k in range(bins.shape[0]):
        start, stop = bins[k]
        centers[k] = 0.5 * (start + stop - 1)
        if method_code == 3:
            first, last = slope_bins[k]
            levels[k] = _mean_distance_numba(
                data[start:stop], _nanmean_numba(slopes[first:last])
            )
        else:
            levels[k] = _spread_numba(data[start:stop], method_code)

    return _interpolate_levels_numba(centers, levels, data.size)


@njit(cache=True, parallel=True)
def _estimate_flat_core_numba(
    flat: np.ndarray,
    lengths: np.ndarray,
    n_bins: int,
    overlap: float,
    method_code: int,
    floor_value: float,
) -> np.ndarray:
    out = np.empty(flat.size, dtype=np.float64)
    offsets = lengths_to_offsets(lengths)

    for p in prange(lengths.size):  # pylint: disable=not-an-iterable
        start = int(offsets[p])
        end = int(offsets[p + 1])
        if end <= start:
            continue

        segment = flat[start:end]
        if n_bins > 1:
            curve = _noise_curve_numba(segment, n_bins, overlap, method_code)
            for i in range(segment.size):
                level = curve[i]
                out[start + i] = level if level >= floor_value else floor_value
        else:
            if method_code == 3:
                level = _mean_distance_numba(segment, _nanmean_numba(np.diff(segment)))
            else:
                level = _spread_numba(segment, method_code)
            out[start:end] = level if level >= floor_value else floor_value

    return out


def estimate_flat_numba(
    intensity: np.ndarray,
    lengths: np.ndarray | None = None,
    nbins: int = 1,
    overlap: float = 0.5,
    method_code: int  = 0,
    denoise_method: str = 'gaussian_numba',
    floor_value: float = 0.0,
) -> np.ndarray:
    """
    Flat-mode parallel noise estimation.

    - Input is a flat 1D signal array.
    - Segmentation must be provided by ``lengths``.
    - ``nbins > 1`` returns piecewise-interpolated noise curve per spectrum.
    - ``nbins == 1`` returns per-spectrum scalar noise repeated on that spectrum.
    """
    if lengths is None:
        raise ValueError("lengths must be provided for flat-mode noise estimation")
    if method_code not in (0, 1, 2, 3):
        raise ValueError(f"Unknown noise estimation method code: {method_code}")

    _, intensity_arr, lengths_arr = prepare_flat_inputs(
        None,
        np.asarray(intensity),
        np.asarray(lengths),
    )

    if method_code == 3:
        return _estimate_flat_core_numba(
            np.asanyarray(intensity_arr, dtype=np.float64),
            lengths_arr,
            int(nbins),
            float(overlap),
            int(method_code),
            float(floor_value),
        )

    # Smooth the flat signal per spectrum and estimate noise from residuals.
    smoothed = smoother(
        intensity_arr,
        method=denoise_method,
        lengths=lengths_arr,
        window=9,
        sd=2.0,
    )

    residuals = np.abs(smoothed - intensity_arr)

    return _estimate_flat_core_numba(
        np.asanyarray(residuals, dtype=np.float64),
        lengths_arr,
        int(nbins),
        float(overlap),
        int(method_code),
        float(floor_value),
    )
