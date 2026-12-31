"""Build a shared reference m/z axis and align spectra to it."""

import math
from dataclasses import dataclass
from fractions import Fraction
from typing import Iterator, Optional, Tuple

import numpy as np
from numpy.typing import NDArray

from massflow.data_manager import MSDataManager
from massflow.tools.funs import prepare_flat_inputs, infer_shared_mz
import massflow.preprocess.numba.peak_align_numba as compute
from massflow.tools.logger import get_logger

logger = get_logger("massflow.peak_alignment")


@dataclass(frozen=True, slots=True)
class MzScale:
    """A unit for distances between m/z values: Da, or a fraction of the m/z.

    Grid steps and automatic tolerances are whole multiples of the ``finest`` step.
    """

    relative: bool
    divisions: int

    @classmethod
    def from_units(cls, units: str) -> "MzScale":
        """Return the scale for 'ppm' or 'relative'; any other unit means Da."""
        return PPM_SCALE if units in ("ppm", "relative") else DA_SCALE

    @property
    def finest(self) -> float:
        """The smallest step a grid may have."""
        return 1 / self.divisions

    def nearest_multiple(self, distance: float) -> float:
        """Round ``distance`` to a whole multiple of the finest step.

        The product is exact, so a distance next to a half-way point goes the right way.
        """
        if not math.isfinite(distance):
            return distance
        return round(Fraction(distance) * self.divisions) / self.divisions

    def grid(self, low: float, high: float, step: float) -> NDArray:
        """Return positions ``step`` apart for the m/z values from ``low`` to ``high``.

        The first position is ``low`` rounded down to a whole number, the last one is within
        a step of ``high`` rounded up: at or beyond it in Da, at or before it for relative
        steps. A relative step refers to the midpoint of the two neighbours.
        """
        low, high = float(math.floor(low)), float(math.ceil(high))
        if not self.relative:
            return np.arange(low, high + step, step, dtype=np.float64)
        if low <= 0:
            logger.warning("A relative m/z grid needs m/z values of at least 1.")
            return np.empty(0, dtype=np.float64)
        growth = (2.0 + step) / (2.0 - step)
        n_steps = (np.log(high) - np.log(low)) / np.log(growth)
        return low * growth ** np.arange(int(n_steps + 1.0), dtype=np.float64)

    def describe(self, distance: float) -> str:
        """Return ``distance`` as text with its unit, precise enough to be used as a setting."""
        return f"{distance * 1e6:.10g} ppm" if self.relative else f"{distance:.10g} Da"


PPM_SCALE = MzScale(relative=True, divisions=2_000_000)  # multiples of half a ppm
DA_SCALE = MzScale(relative=False, divisions=10_000)  # multiples of a tenth of a mDa

# ``binfun`` names the rule that picks the grid step from the closest-peak distances of all
# spectra. Any other name means their average.
STEP_RULES = {"median": np.nanmedian, "min": np.nanmin, "max": np.nanmax}


def _input_validation(
    reference: Optional[NDArray],
    tolerance: float,
) -> None:
    """Validate inputs for peak_aligner."""
    if reference is None or reference.size == 0:
        logger.error("Reference cannot be None or empty.")
        raise ValueError("Reference cannot be None or empty.")
    if reference.size > 1 and not np.all(reference[:-1] <= reference[1:]):
        raise ValueError("reference must be sorted in ascending order")
    if tolerance <= 0:
        logger.error("Tolerance must be a positive number.")
        raise ValueError("Tolerance must be a positive number.")


# ---------------------------------------------------------------------------
# Building the reference axis
# ---------------------------------------------------------------------------


def _mz_batches(
    data_manager: MSDataManager, batch_size: int, max_threads: int = 0
) -> Iterator[tuple[NDArray, NDArray, bool]]:
    """Yield the m/z values and spectrum lengths of each batch, and whether it shares one axis."""
    for mz_data, intensity, lengths, _ in data_manager.flat_generator(
        batch_size=batch_size,
        include_mz=True,
        max_threads=max_threads,
    ):
        if mz_data is None or lengths.size == 0:
            continue
        mz_arr, _, lengths_arr = prepare_flat_inputs(mz_data, intensity, lengths)
        yield mz_arr, lengths_arr, infer_shared_mz(mz_arr, lengths_arr)


def _survey_spectra(
    data_manager: MSDataManager, scale: MzScale, batch_size: int, max_threads: int = 0
) -> tuple[float, float, NDArray]:
    """Return the m/z range of the data and the distance of the closest peaks per spectrum.

    The distance is NaN for a spectrum without two different m/z values. Spectra that have
    only a single m/z value of their own do not count for the range.
    """
    low, high, gaps = math.inf, -math.inf, []
    for mz_arr, lengths, is_shared_mz in _mz_batches(data_manager, batch_size, max_threads):
        if is_shared_mz:
            # All spectra have this one axis, so its gap counts once for each of them.
            _, first, last, gap = compute.measure_axis_jit(mz_arr, scale.relative)
            batch_gaps = np.full(lengths.size, gap)
        else:
            first, last, batch_gaps = compute.measure_axes_flat_parallel_jit(
                mz_arr, lengths, scale.relative
            )
        low, high = min(low, first), max(high, last)
        gaps.append(batch_gaps)

    if low > high:
        message = (
            "No spectrum has two or more m/z values, so neither a reference axis nor a "
            "tolerance can be derived from the data."
        )
        logger.error(message)
        raise ValueError(message)
    return low, high, np.concatenate(gaps)


def _gather_on_grid(
    data_manager: MSDataManager,
    grid: NDArray,
    tolerance: float,
    scale: MzScale,
    batch_size: int,
    max_threads: int = 0,
) -> tuple[NDArray, NDArray]:
    """Return the mean m/z and the number of peaks at each grid point that has any."""
    mz_sums = np.zeros(grid.size, dtype=np.float64)
    counts = np.zeros(grid.size, dtype=np.int64)

    for mz_arr, lengths, is_shared_mz in _mz_batches(data_manager, batch_size, max_threads):
        if is_shared_mz:
            # Spectra of equal length hold the same peaks, so assign those only once.
            for length, n_spectra in zip(*np.unique(lengths, return_counts=True)):
                axis = mz_arr[:length]
                bins = compute.assign_to_grid_flat_parallel_jit(
                    axis, np.array([length]), grid, tolerance, scale.relative
                )
                compute.add_to_grid_jit(axis, bins, int(n_spectra), mz_sums, counts)
        else:
            bins = compute.assign_to_grid_flat_parallel_jit(
                mz_arr, lengths, grid, tolerance, scale.relative
            )
            compute.add_to_grid_jit(mz_arr, bins, 1, mz_sums, counts)

    occupied = np.flatnonzero(counts)
    return mz_sums[occupied] / counts[occupied], counts[occupied]


def _warn_about_narrow_tolerance(
    given: Optional[float], automatic: float, step: float, scale: MzScale
) -> None:
    """Warn if a peak between two grid points can be out of reach of both.

    Such peaks never enter the reference axis, so their signal is lost. ``given`` is the
    tolerance the user asked for, or None if the automatic one is used.
    """

    def is_too_narrow(tolerance: float) -> bool:
        return tolerance < 0.5 * step and not math.isclose(tolerance, 0.5 * step)

    if not is_too_narrow(automatic if given is None else given):
        return
    enough = scale.describe(0.5 * step)
    if given is None:
        subject = f"The automatic tolerance ({scale.describe(automatic)})"
        advice = f"Increase binratio, or set tolerance to at least {enough}."
    else:
        subject = f"tolerance={scale.describe(given)}"
        advice = f"Use at least {enough}."
        if not is_too_narrow(automatic):
            advice += f" Without tolerance, {scale.describe(automatic)} would be used."
    logger.warning(
        f"{subject} is less than half the grid step estimated from the data "
        f"({scale.describe(step)}), so peaks between two grid points can be left out of "
        f"the reference axis, and their signal is lost. {advice}"
    )


def _validate_reference_filter_args(
    min_count: Optional[int],
    min_frequency: Optional[float],
) -> None:
    """Validate optional reference pre-filter parameters."""
    if min_count is not None and (not isinstance(min_count, (int, np.integer)) or min_count < 1):
        logger.error("min_count must be a positive integer when provided.")
        raise ValueError("min_count must be a positive integer when provided")

    if min_frequency is not None and (
        not np.isfinite(min_frequency) or min_frequency < 0.0 or min_frequency > 1.0
    ):
        logger.error("min_frequency must be in [0, 1] when provided.")
        raise ValueError("min_frequency must be in [0, 1] when provided")


def _filter_reference_by_counts(
    reference: NDArray,
    counts: NDArray,
    *,
    n_spectra: int,
    min_count: Optional[int] = None,
    min_frequency: Optional[float] = None,
) -> tuple[NDArray, NDArray]:
    """Filter a reference axis using construction-time support counts."""
    if min_count is None and min_frequency is None:
        return reference, counts

    keep = np.ones(reference.size, dtype=bool)
    if min_count is not None:
        keep &= counts >= int(min_count)

    if min_frequency is not None:
        if n_spectra <= 0:
            logger.error("n_spectra must be positive when min_frequency is provided.")
            raise ValueError("n_spectra must be positive when min_frequency is provided")
        capped_counts = np.minimum(counts, int(n_spectra))
        keep &= capped_counts / float(n_spectra) >= float(min_frequency)

    return reference[keep], counts[keep]


def reference_computer(
    data_manager: MSDataManager,
    reference: Optional[NDArray] = None,
    binfun: str = "median",
    binratio: float = 2.0,
    tolerance: Optional[float] = None,
    units: str = "ppm",
    batch_size: int = 256,
    max_threads: int = 2,
    min_count: Optional[int] = None,
    min_frequency: Optional[float] = None,
) -> Tuple[NDArray, float]:
    """Return a reference m/z axis for all spectra and the tolerance to match them with.

    A given ``reference`` is returned as it is. A given ``tolerance`` is used unchanged.
    If the tolerance is too small for the grid the axis is built on, a warning is logged.
    """
    _validate_reference_filter_args(min_count, min_frequency)
    scale = MzScale.from_units(units)

    low, high, gaps = _survey_spectra(data_manager, scale, batch_size, max_threads)
    typical_gap = float(STEP_RULES.get(binfun, np.nanmean)(gaps))
    # In this order the finest step is also taken if no gap could be measured (NaN).
    step = max(scale.finest, scale.nearest_multiple(typical_gap))
    automatic = scale.nearest_multiple(step * binratio)
    given = tolerance * 1e-6 if tolerance is not None and units == "ppm" else tolerance
    tolerance = automatic if given is None else given

    if reference is not None:
        if min_count is not None or min_frequency is not None:
            logger.info("min_count/min_frequency cannot be applied to a user-provided reference")
        logger.info(f"Using the given reference axis, tolerance {scale.describe(tolerance)}")
        return reference, tolerance

    logger.info(
        f"Building the reference axis: {len(data_manager.ms)} spectra, grid step "
        f"{scale.describe(step)}, tolerance {scale.describe(tolerance)}"
    )
    _warn_about_narrow_tolerance(given, automatic, step, scale)

    grid_mz, grid_counts = _gather_on_grid(
        data_manager, scale.grid(low, high, step), float(tolerance), scale, batch_size, max_threads
    )
    reference, counts = compute.join_close_peaks_jit(
        grid_mz, grid_counts, float(tolerance), scale.relative
    )
    reference, counts = _filter_reference_by_counts(
        reference,
        counts,
        n_spectra=len(data_manager.ms),
        min_count=min_count,
        min_frequency=min_frequency,
    )
    logger.info(f"The reference axis has {reference.size} positions")

    return reference, tolerance


# ---------------------------------------------------------------------------
# Aligning spectra
# ---------------------------------------------------------------------------


def peak_aligner(
    mz_data: NDArray[np.float64],
    intensity: NDArray,
    lengths: NDArray[np.uint32],
    reference: NDArray[np.float64],
    tolerance: float,
    units: str = "ppm",
) -> NDArray:
    """Align a flat batch of spectra to a reference m/z axis."""
    _input_validation(reference=reference, tolerance=tolerance)
    mz_arr, intensity_arr, lengths_arr = prepare_flat_inputs(mz_data, intensity, lengths)

    aligned = compute.align_spectra_flat_parallel_jit(
        mz_data=mz_arr,
        intensity_flat=intensity_arr,
        lengths=lengths_arr,
        reference=np.asarray(reference, dtype=np.float64),
        tolerance=float(tolerance),
        relative=MzScale.from_units(units).relative,
        is_shared_mz=infer_shared_mz(mz_arr, lengths_arr),
    )
    return np.asarray(aligned, dtype=intensity.dtype)
