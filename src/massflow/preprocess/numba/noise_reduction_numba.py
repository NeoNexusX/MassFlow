from typing import Optional
import numpy as np
from numba import njit, prange
from scipy.signal import savgol_coeffs
from massflow.tools.funs import prepare_flat_inputs, lengths_to_offsets


# ==================== JIT-accelerated kernels ====================


@njit(fastmath=True, cache=True)
def _ma_core(
    signal: np.ndarray,
    window: int,
    valid_len: int,
    out: np.ndarray,
) -> None:

    if valid_len <= 0:
        return

    radius = window // 2
    inv_window = 1.0 / window
    left_edge = signal[0]
    right_edge = signal[valid_len - 1]

    # Initialize running sum for the first element
    current_sum = left_edge * np.float64(radius + 1)
    for j in range(1, radius + 1):
        current_sum += signal[j] if j < valid_len else right_edge

    out[0] = current_sum * inv_window

    # Slide the window
    for i in range(1, valid_len):
        leaving_idx = i - 1 - radius
        entering_idx = i + radius

        leaving_val = left_edge if leaving_idx < 0 else np.float64(signal[leaving_idx])
        entering_val = right_edge if entering_idx >= valid_len else np.float64(signal[entering_idx])

        current_sum += entering_val - leaving_val
        out[i] = current_sum * inv_window


@njit(parallel=True, cache=True, fastmath=True)
def _ma_flat_jit(flat: np.ndarray, window: int, lengths: np.ndarray) -> np.ndarray:
    """Flat batch entry point for ma_numba."""
    res = np.empty(flat.size, dtype=flat.dtype)
    offsets = lengths_to_offsets(lengths)

    for p in prange(lengths.size):  # pylint: disable=not-an-iterable
        start = offsets[p]
        end = offsets[p + 1]
        valid_len = end - start
        if valid_len > 0:
            _ma_core(flat[start:end], window, valid_len, res[start:end])

    return res


@njit(fastmath=True, cache=True)
def _savgol_1d_core(signal: np.ndarray,
                    kernels: np.ndarray
) -> np.ndarray:

    """Core 1D Savitzky-Golay routine handling position-dependent convolution kernels."""
    n = signal.size
    window = kernels.shape[0]
    half = window // 2
    res = np.empty(n, dtype=signal.dtype)
    for i in range(n):
        if n < window:
            pos = half
        elif i < half:
            pos = i
        elif i >= n - half:
            pos = window - (n - i)
        else:
            pos = half

        k_weights = kernels[pos]
        start = i - pos
        val = np.float64(0.0)
        for j in range(window):
            idx = start + j
            if idx < 0:
                idx = 0
            elif idx >= n:
                idx = n - 1
            val += signal[idx] * k_weights[j]
        res[i] = val
    return res


@njit(fastmath=True, cache=True, parallel=True)
def savgol_flat_jit(flat: np.ndarray, kernels: np.ndarray, lengths: np.ndarray) -> np.ndarray:
    """Flat Savitzky-Golay entry point. Parallel over spectra segments."""
    res = np.empty(flat.size, dtype=flat.dtype)
    offsets = lengths_to_offsets(lengths)
    for p in prange(lengths.size):  # pylint: disable=not-an-iterable
        start = offsets[p]
        end = offsets[p + 1]
        if end > start:
            res[start:end] = _savgol_1d_core(flat[start:end], kernels)
    return res


@njit(fastmath=True, cache=True)
def _convolve1d_core_edge(signal: np.ndarray, kernel: np.ndarray) -> np.ndarray:
    """Core 1D convolution routine with edge padding."""
    n = signal.size
    k_len = kernel.size
    half = k_len // 2
    res = np.empty(n, dtype=signal.dtype)

    for i in range(n):
        val = np.float64(0.0)
        for j in range(k_len):
            idx = i - half + j
            if idx < 0:
                idx = 0
            elif idx >= n:
                idx = n - 1
            val += signal[idx] * kernel[j]
        res[i] = val
    return res


@njit(fastmath=True, cache=True, parallel=True)
def convolve1d_flat_jit(flat: np.ndarray, kernel: np.ndarray, lengths: np.ndarray) -> np.ndarray:
    """Flat convolution entry point. Parallel over spectra segments."""
    res = np.empty(flat.size, dtype=flat.dtype)
    offsets = lengths_to_offsets(lengths)
    for p in prange(lengths.size):  # pylint: disable=not-an-iterable
        start = offsets[p]
        end = offsets[p + 1]
        if end > start:
            res[start:end] = _convolve1d_core_edge(flat[start:end], kernel)
    return res


# ==================== Flat numba wrappers ====================


def moving_average_numba(
    intensity: np.ndarray,
    window: int = 5,
    lengths: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Flat-mode moving-average smoothing."""
    if window < 1:
        raise ValueError("window must be >= 1")

    window = window + 1 if window % 2 == 0 else window
    _, intensity_arr, lengths_arr = prepare_flat_inputs(None, intensity, lengths)

    return _ma_flat_jit(intensity_arr, window, lengths_arr)


def savgol_filter_numba(
    intensity: np.ndarray,
    window: int = 5,
    polyorder: int = 3,
    deriv: int = 0,
    delta: float = 1.0,
    lengths: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Flat-mode Savitzky-Golay smoothing."""
    actual_window = max(3, window + (1 - window % 2))
    if polyorder >= actual_window:
        raise ValueError("polyorder must be < window")

    _, intensity_arr, lengths_arr = prepare_flat_inputs(None, intensity, lengths)

    kernels = np.zeros((actual_window, actual_window), dtype=np.float64)
    for pos in range(actual_window):
        kernels[pos] = savgol_coeffs(
            actual_window, polyorder, deriv=deriv, delta=delta, pos=pos, use="dot"
        ).astype(np.float64)

    return savgol_flat_jit(intensity_arr, kernels, lengths_arr)


def gaussian_filter_numba(
    intensity: np.ndarray,
    window: int = 5,
    sd: Optional[float] = None,
    lengths: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Flat-mode Gaussian smoothing."""
    if window < 1:
        raise ValueError("window must be >= 1")

    # Ensure window is odd
    if window % 2 == 0:
        window += 1

    if sd is None:
        sd = window / 4.0
    if sd <= 0:
        raise ValueError("sd must be positive")

    _, intensity_arr, lengths_arr = prepare_flat_inputs(None, intensity, lengths)

    # Generate Gaussian kernel
    x = np.arange(-(window // 2), window // 2 + 1, dtype=np.float64)
    kernel = np.exp(-0.5 * (x / sd) ** 2)
    kernel /= kernel.sum()

    return convolve1d_flat_jit(intensity_arr, kernel, lengths_arr)
