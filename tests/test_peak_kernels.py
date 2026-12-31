"""Check the peak kernels against direct, slow implementations of their definitions."""

import logging
import re

import numpy as np
import pytest

from massflow.preprocess.helper.baseline_correction_helper import baseline_corrector
from massflow.preprocess.helper.est_noise_helper import estimator
from massflow.preprocess.helper.noise_reduction_helper import smoother
from massflow.preprocess.helper.normalizer_helper import normalizer
from massflow.preprocess.helper.peak_align_helper import (
    DA_SCALE,
    PPM_SCALE,
    peak_aligner,
    reference_computer,
)
from massflow.preprocess.helper.peak_pick_helper import peak_picker
from massflow.preprocess.numba import extrema_numba as extrema
from massflow.preprocess.numba import peak_align_numba as align
from massflow.preprocess.numba.est_noise_numba import split_into_bins_numba
from massflow.preprocess.numba.loess_numba import loess_jit


def _random_signals(seed: int, count: int):
    """Yield short signals with plateaus, NaN and infinities."""
    rng = np.random.default_rng(seed)
    for case in range(count):
        size = int(rng.integers(1, 60))
        x = rng.integers(0, 6, size).astype(np.float64)
        if case % 2:
            x += rng.random(size)
        if case % 3 == 0:
            x[rng.random(size) < 0.08] = np.nan
            x[rng.random(size) < 0.04] = np.inf
        yield x.astype(np.float32) if case % 4 == 0 else x


def _distance(observed: float, other: float, relative: bool) -> float:
    return abs(observed - other) / (observed if relative else 1.0)


class _Batches:
    """The part of a data manager that the reference computation uses."""

    def __init__(self, *batches):
        self.batches = batches
        self.ms = range(sum(lengths.size for _, _, lengths, _ in batches))

    def flat_generator(self, **_):
        yield from self.batches


def _picked(x, **criteria) -> list[int]:
    """Return the positions of the peaks that peak_picker keeps in one spectrum."""
    x = np.asarray(x, dtype=np.float64)
    mz, _, _ = peak_picker(
        np.arange(float(x.size)), x, np.array([x.size]), width=3, **criteria
    )
    return mz.astype(int).tolist()


def _processed(*spectra) -> _Batches:
    """One batch of spectra that have their own m/z values."""
    lengths = np.array([len(s) for s in spectra], dtype=np.uint32)
    mz = np.concatenate(spectra).astype(np.float64)
    return _Batches((mz, np.ones(mz.size), lengths, None))


def _measured_batches(rng: np.random.Generator, truth: np.ndarray, n_batches: int):
    """Spectra that each see most of ``truth`` with an error of about 0.5 ppm."""
    batches = []
    for _ in range(n_batches):
        spectra = [
            np.sort(truth * (1 + rng.normal(0, 5e-7, truth.size)))[
                rng.random(truth.size) < 0.8
            ]
            for _ in range(20)
        ]
        mz = np.concatenate(spectra)
        lengths = np.array([s.size for s in spectra], dtype=np.uint32)
        batches.append((mz, rng.uniform(1, 9, mz.size), lengths, None))
    return batches


# ---------------------------------------------------------------------------
# Peak shape
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("width", [1, 3, 5, 8, 15])
def test_apexes_match_their_definition(width: int) -> None:
    r = width // 2
    for x in _random_signals(width, 400):
        expected = []
        for i in range(r, x.size - r):
            before = [v for v in x[i - r : i] if np.isfinite(v)]
            after = [v for v in x[i + 1 : i + r + 1] if np.isfinite(v)]
            if (
                np.isfinite(x[i])
                and all(v < x[i] for v in before)
                and all(v <= x[i] for v in after)
                and any(v < x[i] for v in before + after)
            ):
                expected.append(i)
        assert extrema.find_apexes_jit(x, width).tolist() == expected


def test_prominence_matches_its_definition() -> None:
    for x in _random_signals(1, 600):
        apexes = extrema.find_apexes_jit(x, 3)
        expected = []
        for p in apexes:
            bases = []
            for side in (x[p::-1], x[p:]):
                higher = np.flatnonzero(side > x[p])
                bases.append(np.nanmin(side[: higher[0]] if higher.size else side))
            expected.append(x[p] - max(bases))
        np.testing.assert_array_equal(
            extrema.measure_prominence_jit(x, apexes), np.asarray(expected)
        )


def test_peak_foot_crosses_only_narrow_bumps() -> None:
    #                0    1    2    3    4    5    6    7    8    9   10
    x = np.array([5.0, 9.0, 6.0, 4.0, 4.5, 3.0, 2.0, 2.5, 2.6, 1.0, 0.0])
    assert extrema.peak_foot_jit(x, 1, 1) == 6  # over the bump at 4, not the one at 7-8
    assert extrema.peak_foot_jit(x[::-1].copy(), 9, -1) == 4
    assert extrema.peak_foot_jit(x, 1, -1) == 0


@pytest.mark.parametrize(
    "x, apex, foot",
    [
        ([0.0, 5.0, 5.0, 7.0, 0.0], 1, 4),  # a rise before the first descent is ignored
        ([9.0, 2.0, 3.0, 2.0, 0.0], 0, 1),  # behind the bump: equal to the foot, not lower
        ([9.0, 2.0, 2.0, 3.0, 1.0], 0, 1),  # the bump does not follow the foot directly
    ],
)
def test_peak_foot_limits(x, apex: int, foot: int) -> None:
    assert extrema.peak_foot_jit(np.array(x), apex, 1) == foot


def test_infinite_intensity_is_not_a_peak() -> None:
    x = np.array([0, 1, 3, 1, 0, 0, 5, np.inf, 1, 0, 0, 2, 4, 2, 0], dtype=np.float64)
    assert _picked(x, snr=0) == [2, 6, 8, 12]


def test_peak_criteria() -> None:
    x = [0, 5, 3, 4, 0]  # prominences 5 and 1
    assert _picked(x, snr=0, prominence=1.0) == [1, 3]
    assert _picked(x, snr=0, prominence=1.5) == [1]
    x = [0, 8, 0, 4, 0]
    assert _picked(x, snr=0, relheight=0.5) == [1, 3]
    assert _picked(x, snr=0, relheight=0.6) == [1]
    # Heights are relative to the tallest prominent peak, which is 4 here and not 10.
    x = [9, 10, 9, 0, 4, 0, 1.5, 0]
    assert _picked(x, snr=0, prominence=1.5, relheight=0.3) == [4, 6]


def test_peaks_must_exceed_the_noise() -> None:
    x = np.random.default_rng(10).exponential(1, 500)
    peaks = np.array(_picked(x, snr=0))
    noise = estimator(x, np.array([500]), nbins=3, method="mad")
    ratios = x[peaks] / noise[peaks]
    limit = np.sort(ratios)[peaks.size // 2]  # one peak has exactly this ratio
    assert _picked(x, snr=limit, nbins=3) == peaks[ratios >= limit].tolist()

    silent = np.zeros(50)
    silent[20] = 1e-3
    assert _picked(silent, snr=1e6) == [20]  # every peak counts if there is no noise


def test_picking_uses_the_axis_of_each_spectrum() -> None:
    axis = np.arange(100.0, 105.0)
    x = np.array([0, 5, 1, 3, 0, 0, 1, 7, 1, 0], dtype=np.float64)
    lengths = np.array([5, 5])
    for mz, expected in (
        (axis, [101, 103, 102]),  # one axis for all
        (np.concatenate([axis, axis + 10]), [101, 103, 112]),
    ):
        picked, heights, counts = peak_picker(mz, x, lengths, width=3, snr=0)
        assert picked.tolist() == expected
        assert heights.tolist() == [5, 3, 7] and counts.tolist() == [2, 1]


def test_locmin_baseline_joins_local_minima() -> None:
    x = np.array([4.0, 6.0, 2.0, 5.0, 9.0, 3.0, 7.0, 8.0])
    corrected, _ = baseline_corrector(x, method="locmin_numba", width=3)
    baseline = np.interp(np.arange(8), [0, 2, 5, 7], [4.0, 2.0, 3.0, 8.0])
    np.testing.assert_allclose(corrected, np.maximum(x - baseline, 0), atol=1e-12)

    _, envelope = baseline_corrector(x, method="locmin_numba", width=3, upper=True)
    np.testing.assert_allclose(
        envelope, np.interp(np.arange(8), [0, 1, 4, 7], [4.0, 6.0, 9.0, 8.0])
    )
    x[1] = np.nan  # a gap is no minimum
    _, with_gap = baseline_corrector(x, method="locmin_numba", width=3)
    np.testing.assert_allclose(with_gap, baseline)
    _, short = baseline_corrector(np.array([3.0, 5.0]), method="locmin_numba", width=3)
    np.testing.assert_allclose(short, [3.0, 3.0])


@pytest.mark.parametrize("decreasing", [True, False])
def test_snip_baseline_matches_its_definition(decreasing: bool) -> None:
    rng = np.random.default_rng(3)
    lengths = [*range(1, 13)] * 3 + [41]
    spectra = [rng.uniform(0, 100, n) for n in lengths]
    expected = []
    for x in spectra:
        level = x
        reaches = range(1, min(6, (x.size - 1) // 2) + 1)
        for r in reversed(reaches) if decreasing else reaches:
            clipped = level.copy()
            for i in range(r, x.size - r):
                clipped[i] = min(level[i], (level[i - r] + level[i + r]) / 2)
            level = clipped
        expected.append(level)
    _, baseline = baseline_corrector(
        np.concatenate(spectra), method="snip_numba", m=6, decreasing=decreasing,
        lengths=np.array(lengths),
    )
    np.testing.assert_allclose(baseline, np.concatenate(expected), rtol=1e-12)


def test_snip_reaches_100_samples_by_default() -> None:
    x = 1e3 * np.exp(-(((np.arange(400) - 200) / 60) ** 2))
    default, *others = (
        baseline_corrector(x, method="snip_numba", m=m)[1] for m in (None, 99, 100, 101)
    )
    assert [np.array_equal(default, other) for other in others] == [False, True, False]


def _loess(values: np.ndarray, window: int, rounds: int) -> np.ndarray:
    """Fit a line at every 100th part of the signal and join the fitted values."""
    n = values.size
    places = np.unique([*range(0, n, max(1, (n - 1) // 100)), n - 1])
    trust = np.ones(n)
    for _ in range(rounds + 1):
        heights = []
        for place in places:
            start = min(max(place - window // 2, 0), n - window)
            near = np.arange(start, start + window)
            distance = np.abs(near - place)
            weight = trust[near] * (1 - (distance / distance.max()) ** 3) ** 3
            line = np.polyfit(near - place, values[near], 1, w=np.sqrt(weight))
            heights.append(line[1])
        curve = np.interp(np.arange(n), places, heights)
        misfit = np.abs(values - curve)
        ratio = np.minimum(misfit / (6 * np.median(misfit)), 1)
        trust = (1 - ratio**2) ** 2
    return curve


@pytest.mark.parametrize("rounds", [0, 4])
@pytest.mark.parametrize("n, span, window", [(100, 0.29, 29), (40, 1.0, 40), (1250, 0.1, 125)])
def test_loess_baseline_matches_its_definition(
    n: int, span: float, window: int, rounds: int
) -> None:
    rng = np.random.default_rng(n)
    spectra = [rng.uniform(0, 100, n), rng.uniform(0, 5, n) + np.linspace(50, 0, n)]
    options = {"method": "locmin_numba", "width": 3, "lengths": np.array([n, n])}
    _, minima = baseline_corrector(np.concatenate(spectra), **options)
    _, smooth = baseline_corrector(
        np.concatenate(spectra), smooth="loess", span=span, niter=rounds, **options
    )
    expected = [_loess(values, window, rounds) for values in np.split(minima, 2)]
    np.testing.assert_allclose(smooth, np.concatenate(expected), rtol=1e-9)


def test_loess_keeps_lines_and_ignores_outliers() -> None:
    line = 7 - 2 * np.arange(300.0)
    np.testing.assert_allclose(loess_jit(line, 0.1, 5), line, atol=1e-9)
    for n in (0, 1, 2):
        np.testing.assert_array_equal(loess_jit(line[:n], 0.1, 5), line[:n])

    noisy = line + np.random.default_rng(0).normal(0, 0.1, 300)
    spoiled = noisy.copy()
    spoiled[[40, 150, 299]] += 100
    np.testing.assert_allclose(loess_jit(spoiled, 0.1, 5), line, atol=0.3)
    assert np.abs(loess_jit(spoiled, 0.1, 0) - line).max() > 5


def test_loess_does_not_overshoot_beside_scattered_samples() -> None:
    for seed in range(100):
        rng = np.random.default_rng(seed)
        values = rng.normal(0, 1, 200)
        values[-15:] = rng.uniform(0, 1e3, 15)
        curve = loess_jit(values, 0.1, 5)
        assert values.min() - 1 < curve.min() and curve.max() < values.max() + 1


def test_peak_area_covers_the_peak_from_foot_to_foot() -> None:
    mz = np.array([100.0, 100.5, 101.5, 102.0, 104.0, 105.0, 106.0, 106.2, 107.0])
    x = np.array([3.0, 1.0, 4.0, 9.0, 2.0, 6.0, 7.0, 6.0, 0.0])
    _, area, _ = peak_picker(mz, x, np.array([9]), width=3, snr=0, return_type="area")
    np.testing.assert_allclose(
        area, [np.trapezoid(x[1:5], mz[1:5]), np.trapezoid(x[4:9], mz[4:9])]
    )


def test_reference_point_is_the_closest_within_tolerance() -> None:
    mz = np.array([100.0, 100.25, 100.75, 101.0])
    x = np.array([1.0, 2.0, 4.0, 8.0])
    for ref, tolerance, expected in [
        (100.3, 0.1, 2.0),
        (100.5, 0.25, 2.0),  # equally close: the lower one
        (100.6, 0.5, 4.0),
        (101.5, 0.5, 8.0),
        (99.0, 0.5, None),
    ]:
        scaled = normalizer(x, "ref_numba", mz_flat=mz, ref=ref, ref_tolerance=tolerance)
        np.testing.assert_array_equal(scaled, x if expected is None else x / expected)


# ---------------------------------------------------------------------------
# Reference axis and alignment
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("units", ["ppm", "Da"])
@pytest.mark.parametrize("spacing", [0.5, 5.0])
def test_alignment_uses_nearest_peak(units: str, spacing: float) -> None:
    rng = np.random.default_rng(5)
    tolerance = 1e-5 if units == "ppm" else 2e-3
    for _ in range(150):
        n_ref = int(rng.integers(1, 120))
        reference = 200 * np.cumprod(1 + rng.uniform(0.1, 1, n_ref) * spacing * 1e-5)
        n_peak = int(rng.integers(1, 60))
        mz = np.sort(rng.choice(reference, n_peak) * (1 + rng.normal(0, 1e-5, n_peak)))
        intensity = rng.uniform(1, 9, n_peak)

        expected = np.zeros(n_ref)
        for i, ref in enumerate(reference):
            gaps = [_distance(peak, ref, units == "ppm") for peak in mz]
            if min(gaps) <= tolerance:
                expected[i] = intensity[int(np.argmin(gaps))]
        aligned = peak_aligner(
            mz, intensity, np.array([n_peak]), reference, tolerance, units=units
        )
        np.testing.assert_array_equal(aligned[0], expected)


def test_alignment_limits() -> None:
    for mz, reference, tolerance, units, expected in [
        ([100.0, 100.5], 100.25, 0.25, "da", 1.0),  # equally close: the lower peak
        ([100.5], 100.0, 0.00498, "ppm", 1.0),  # 0.5 / 100.5, relative to the peak
        ([100.5], 100.0, 0.00497, "ppm", 0.0),
        ([100.0, np.nan], 100.001, 0.01, "da", 1.0),  # NaN fills up a short spectrum
    ]:
        aligned = peak_aligner(
            np.array(mz), np.arange(1.0, 1 + len(mz)), np.array([len(mz)]),
            np.array([reference]), tolerance, units=units,
        )
        assert aligned.tolist() == [[expected]]


def test_alignment_uses_the_axis_of_each_spectrum() -> None:
    x = np.array([1.0, 2.0, 3.0, 4.0])
    reference = np.array([100.0, 200.0, 300.0])
    for mz, expected in (
        (reference[:2], [[1, 2, 0], [3, 4, 0]]),  # one axis for all
        (reference[[0, 1, 1, 2]], [[1, 2, 0], [0, 3, 4]]),
    ):
        aligned = peak_aligner(mz, x, np.array([2, 2]), reference, 0.1, units="da")
        assert aligned.tolist() == expected


@pytest.mark.parametrize("relative", [True, False])
@pytest.mark.parametrize("order", ["ascending", "shuffled"])
def test_grid_assignment_keeps_closest_peak_per_bin(relative: bool, order: str) -> None:
    rng = np.random.default_rng(6)
    if relative:
        grid, tolerance = 100 * np.power(1 + 1e-4, np.arange(3000.0)), 6e-5
    else:
        grid, tolerance = np.arange(0.0, 30.0, 0.01), 0.006
    for _ in range(60):
        mz = np.sort(rng.uniform(grid[0] - 0.02, grid[600] + 0.02, 300))
        if order == "shuffled":
            mz = rng.permutation(mz)

        best = {}
        for i, value in enumerate(mz):
            gaps = np.array([_distance(value, g, relative) for g in grid[:700]])
            k = int(np.argmin(gaps))
            if gaps[k] <= tolerance and (k not in best or gaps[k] < best[k][0]):
                best[k] = (gaps[k], i)
        expected = np.full(mz.size, -1)
        for k, (_, i) in best.items():
            expected[i] = k

        bins = align.assign_to_grid_flat_parallel_jit(
            mz, np.array([mz.size]), grid, tolerance, relative
        )
        np.testing.assert_array_equal(bins, expected)


def test_grid_assignment_of_equally_close_peaks() -> None:
    def assign(*mz):
        return align.assign_to_grid_flat_parallel_jit(
            np.array(mz), np.array([len(mz)]), np.arange(3.0), 0.5, False
        ).tolist()

    assert assign(0.5) == [0]  # between two grid points: the lower one
    assert assign(0.75, 1.25) == [1, -1]  # two peaks for one grid point: the first one
    assert assign(1.25, 0.75) == [1, -1]


def test_joining_separates_peaks_at_gaps_and_dips() -> None:
    mz = np.array([1.0, 1.1, 1.2, 1.3, 1.4, np.nan, 5.0, 5.1])
    support = np.array([2, 8, 1, 6, 2, 1, 3, 3])
    joined, total = align.join_close_peaks_jit(mz, support, 0.15, False)
    assert total.tolist() == [11, 8, 6]
    np.testing.assert_allclose(
        joined,
        [
            np.average(mz[part], weights=support[part])
            for part in (slice(0, 3), slice(3, 5), slice(6, 8))
        ],
    )


@pytest.mark.parametrize("scale", [PPM_SCALE, DA_SCALE])
def test_grid_covers_the_range_in_even_steps(scale) -> None:
    step = 25 * scale.finest
    grid = scale.grid(200.0, 210.0, step)
    distance = np.diff(grid)
    if scale.relative:
        distance /= 0.5 * (grid[1:] + grid[:-1])
    np.testing.assert_allclose(distance, step, rtol=1e-6)
    reach = step * (210.0 if scale.relative else 1.0)
    assert grid[0] == 200.0 and abs(grid[-1] - 210.0) <= 1.001 * reach


@pytest.mark.parametrize(
    "scale, value, expected",
    [
        (DA_SCALE, 0.12344, 0.1234),
        (DA_SCALE, 0.12346, 0.1235),
        (DA_SCALE, 0.0375, 0.0375),
        (PPM_SCALE, 3.7e-6, 3.5e-6),
        (PPM_SCALE, 3.8e-6, 4e-6),
        (PPM_SCALE, 1e-7, 0.0),
        # As binary numbers these lie just beside a half-way point.
        (DA_SCALE, 0.00095, 0.0009),
        (PPM_SCALE, 1.25e-6, 1.5e-6),
    ],
)
def test_distances_round_to_multiples_of_the_finest_step(scale, value, expected) -> None:
    assert scale.nearest_multiple(value) == pytest.approx(expected, rel=1e-12, abs=0)


@pytest.mark.parametrize("units, tolerance", [("ppm", 10.0), ("da", 0.01)])
def test_reference_axis_recovers_true_positions(units: str, tolerance: float) -> None:
    rng = np.random.default_rng(7)
    truth = np.sort(rng.choice(np.arange(201.0, 899.0, 0.5), 80, replace=False))
    batches = _measured_batches(rng, truth, n_batches=3)
    # Two extra peaks per batch set the grid step: about 4 ppm at m/z 1000, or 0.004 Da.
    for i, (mz, _, lengths, _) in enumerate(batches):
        mz = np.concatenate([mz, [1000.0, 1000.004]])
        lengths = np.append(lengths, 2).astype(np.uint32)
        batches[i] = (mz, np.ones(mz.size), lengths, None)
    reference, used = reference_computer(
        _Batches(*batches), tolerance=tolerance, units=units, binfun="min"
    )
    assert used == pytest.approx(tolerance * (1e-6 if units == "ppm" else 1.0))
    np.testing.assert_allclose(reference[:-1], truth, rtol=5e-7)
    np.testing.assert_allclose(reference[-1], 1000.002, rtol=1e-9)


def test_shared_axis_counts_every_spectrum() -> None:
    axis = np.array([200.0, 250.0, 300.0])
    lengths = np.array([3, 3, 2, 3], dtype=np.uint32)
    shared = _Batches((axis, np.ones(11), lengths, None))
    separate = _processed(*(axis[:n] for n in lengths))
    for batches in (shared, separate):
        for min_count, expected in ((3, axis), (4, axis[:2]), (5, axis[:0])):
            reference, _ = reference_computer(
                batches, units="da", binratio=0.5, min_count=min_count
            )
            np.testing.assert_allclose(reference, expected, rtol=1e-12)


def test_reference_axis_drops_rare_and_unreachable_peaks() -> None:
    batches = _processed([100.0, 100.5, 110.0], [100.2, 110.0], [110.0, 120.0])
    # The grid step is 0.5, so the peak at 100.2 is 0.2 away from the closest grid point.
    for options, expected in [
        (dict(tolerance=0.15), [100.0, 100.5, 110.0, 120.0]),
        (dict(tolerance=0.25, min_frequency=1.0), [110.0]),
        (dict(tolerance=0.25, min_frequency=0.5), [100.1, 110.0]),
    ]:
        reference, _ = reference_computer(batches, binfun="min", units="da", **options)
        np.testing.assert_allclose(reference, expected)


@pytest.mark.filterwarnings("ignore:All-NaN slice")
def test_automatic_tolerance_follows_the_closest_peaks() -> None:
    batches = _processed(
        [100.0, 100.02, 150.0], [100.0, 100.05], [120.0], [100.0, 100.11]
    )
    for binfun, gap in (("min", 0.02), ("median", 0.05), ("mean", 0.06), ("max", 0.11)):
        for ratio in (1.0, 2.0):
            _, tolerance = reference_computer(
                batches, binfun=binfun, binratio=ratio, units="da"
            )
            assert tolerance == pytest.approx(gap * ratio, abs=1e-12)
    # The result is a multiple of 0.0001 Da, and at least that if no peaks differ.
    _, tolerance = reference_computer(batches, binfun="min", binratio=1.333, units="da")
    assert tolerance == pytest.approx(0.0267, abs=1e-12)
    same = _processed([100.0, 100.0], [100.0, 100.0])
    assert reference_computer(same, units="da")[1] == pytest.approx(0.0002, abs=1e-12)


def test_gap_of_a_shared_axis_counts_for_every_spectrum() -> None:
    shared = (np.array([100.0, 100.02]), np.ones(6), np.full(3, 2, np.uint32), None)
    separate = _processed([100.0, 100.05], [100.0, 100.05]).batches[0]
    _, tolerance = reference_computer(
        _Batches(shared, separate), binfun="median", binratio=1.0, units="da"
    )
    assert tolerance == pytest.approx(0.02, abs=1e-12)


def test_reference_axis_needs_a_spectrum_with_two_peaks() -> None:
    for batches in (_processed([100.0], [100.01], [200.0]), _Batches()):
        with pytest.raises(ValueError, match="No spectrum has two or more m/z values"):
            reference_computer(batches)


def _two_peaks_one_step_apart(units: str, step: float) -> _Batches:
    """Return spectra whose automatic grid has the given step."""
    second = 100 * (2 + step) / (2 - step) if units == "ppm" else 100 + step
    return _processed([100.0, second, 500.0], [100.0, second])


def _reference_and_warnings(caplog, *args, **kwargs) -> tuple:
    """Return the result of reference_computer and the warnings it logged."""
    caplog.clear()
    logger = logging.getLogger("massflow.peak_alignment")
    logger.addHandler(caplog.handler)
    try:
        result = reference_computer(*args, **kwargs)
    finally:
        logger.removeHandler(caplog.handler)
    return result, [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]


@pytest.mark.parametrize(
    "units, tolerance, is_too_small",
    [
        ("ppm", 24.0, True),
        ("ppm", 25.0, False),  # exactly half a grid step
        ("ppm", None, False),
        ("da", 0.0024, True),
        ("da", 0.0025, False),
        ("da", None, False),
    ],
)
def test_tolerance_below_half_a_grid_step_warns(
    caplog, units: str, tolerance: float | None, is_too_small: bool
) -> None:
    step = 50e-6 if units == "ppm" else 0.005
    batches = _two_peaks_one_step_apart(units, step)
    (_, used), warnings = _reference_and_warnings(
        caplog, batches, tolerance=tolerance, units=units
    )
    if tolerance is not None:  # the warning never changes the tolerance
        assert used == pytest.approx(tolerance * (1e-6 if units == "ppm" else 1.0))
    assert len(warnings) == int(is_too_small)
    if is_too_small:
        step, half, automatic = (
            ("50 ppm", "25 ppm", "100 ppm") if units == "ppm"
            else ("0.005 Da", "0.0025 Da", "0.01 Da")
        )
        assert f"({step})" in warnings[0] and f"at least {half}" in warnings[0]
        assert f"{automatic} would be used" in warnings[0]

    # A given reference is not built on a grid, so there is nothing to warn about.
    given = np.array([100.0])
    (kept, _), warnings = _reference_and_warnings(
        caplog, batches, given, tolerance=tolerance, units=units
    )
    assert kept is given and not warnings


@pytest.mark.parametrize(
    "units, step",
    [("ppm", 12.5e-6), ("ppm", 20010.5e-6), ("da", 0.0123), ("da", 123.4567)],
)
def test_the_tolerance_named_in_the_warning_is_enough(caplog, units, step) -> None:
    batches = _two_peaks_one_step_apart(units, step)
    _, (message,) = _reference_and_warnings(caplog, batches, tolerance=1e-3, units=units)
    advised = float(re.search(r"at least (\S+)", message).group(1))
    _, warnings = _reference_and_warnings(caplog, batches, tolerance=advised, units=units)
    assert not warnings


def test_warning_about_a_small_binratio(caplog) -> None:
    batches = _two_peaks_one_step_apart("ppm", 50e-6)
    (_, used), (message,) = _reference_and_warnings(caplog, batches, binratio=0.4)
    assert used == pytest.approx(20e-6)
    assert message.startswith("The automatic tolerance (20 ppm)")
    assert "Increase binratio" in message and "at least 25 ppm" in message
    assert not _reference_and_warnings(caplog, batches, binratio=0.5)[1]

    # The automatic value would not help here, so it is not mentioned.
    _, (message,) = _reference_and_warnings(caplog, batches, tolerance=1, binratio=0.4)
    assert message.startswith("tolerance=1 ppm") and message.endswith("at least 25 ppm.")


@pytest.mark.parametrize("order", ["ascending", "shuffled"])
def test_axis_measurements(order: str) -> None:
    mz = np.array([100.0, 100.0, 100.5, np.nan, 200.0, 200.2])
    if order == "shuffled":
        mz = mz[[4, 0, 3, 5, 2, 1]]
    assert align.measure_axis_jit(mz, False) == pytest.approx((5, 100.0, 200.2, 0.2))
    assert align.measure_axis_jit(mz, True) == pytest.approx(
        (5, 100.0, 200.2, 0.2 / 200.1)
    )


def test_batch_measurements_skip_spectra_with_one_peak() -> None:
    mz = np.array([700.0, 100.0, 101.0, 90.5, 91.0, 101.5, np.nan, 5.0])
    lengths = np.array([1, 2, 0, 3, 2], dtype=np.uint32)
    low, high, gaps = align.measure_axes_flat_parallel_jit(mz, lengths, False)
    assert (low, high) == (90.5, 101.5)
    np.testing.assert_allclose(gaps, [np.nan, 1.0, np.nan, 0.5, np.nan])


# ---------------------------------------------------------------------------
# Noise bins
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("overlap", [0.0, 0.2, 0.5, 0.75])
def test_bins_cover_the_data_and_overlap(overlap: float) -> None:
    for size in (1, 2, 7, 100, 1001):
        for n_bins in (1, 2, 5, 12):
            bins = split_into_bins_numba(np.zeros(size), n_bins, overlap)
            assert bins.shape == (min(n_bins, size), 2)
            assert (bins[0, 0], bins[-1, 1]) == (0, size)
            assert np.all(bins[1:, 0] <= bins[:-1, 1])  # no sample is left out
            if size >= 100 and n_bins > 1:
                widths = bins[:, 1] - bins[:, 0]
                shared = bins[:-1, 1] - bins[1:, 0]
                assert np.ptp(widths) <= 2
                np.testing.assert_allclose(shared, overlap * widths[:-1], atol=2)


@pytest.mark.parametrize("nbins", [1, 2, 4])
@pytest.mark.parametrize("method", ["sd", "mad", "quantile", "diff"])
def test_noise_levels_match_their_definition(method: str, nbins: int) -> None:
    size = 300
    lengths = np.array([size])
    x = np.random.default_rng(4).normal(10, 1, size) + np.linspace(0, 60, size) ** 1.5
    smoothed = smoother(x, method="gaussian_numba", lengths=lengths, window=9, sd=2.0)
    residuals = np.abs(x - smoothed)

    levels = []
    bins = split_into_bins_numba(x, nbins)
    slope_bins = split_into_bins_numba(np.diff(x), nbins)
    for (start, stop), (first, last) in zip(bins, slope_bins):
        part = residuals[start:stop]
        levels.append({
            "sd": np.std(part, ddof=1),
            "mad": 1.4826 * np.median(np.abs(part - np.median(part))),
            "quantile": np.quantile(part, 0.95),
            "diff": np.mean(np.abs(x[start:stop] - np.mean(np.diff(x)[first:last]))),
        }[method])
    # Up to four levels are joined by the polynomial that passes through all of them.
    middles = bins.mean(axis=1) - 0.5
    curve = np.polyfit(middles - size / 2, levels, nbins - 1)
    expected = np.maximum(np.polyval(curve, np.arange(size) - size / 2), 0)

    # A spectrum in front of this one does not change the result.
    noise = estimator(np.append(x[:200], x), np.array([200, size]), nbins=nbins, method=method)
    np.testing.assert_allclose(noise[200:], expected, rtol=1e-6)
