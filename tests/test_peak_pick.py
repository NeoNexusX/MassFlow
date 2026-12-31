from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pytest

from massflow.data_manager import MSDataManagerImzML
from massflow.module import MassSpectrumSet
from massflow.preprocess.helper.peak_pick_helper import peak_picker
from massflow.preprocess.preprocessor import Preprocessor

ROUND = 3
FILEPATH = Path("./data/example_file.imzML")


def _require_imzml_pair(path: Path) -> None:
    if not path.exists() or not path.with_suffix(".ibd").exists():
        pytest.skip(f"Missing real imzML test data: {path} and matching .ibd")


def run_peak_pick(
    data_manager: MSDataManagerImzML,
    method: str,
    width: int = 5,
    snr: float = 2.0,
    return_type: str = "height",
    prominence: float | None = None,
    relheight: float | None = None,
    nbins: int = 1,
    overlap: float = 0.5,
    batch_size: int = 256,
) -> MSDataManagerImzML:
    """Run peak picking with specified parameters and return the resulting data manager."""
    output_path = Path("temp") / f"peak_pick_{method}.imzML"
    return (
        Preprocessor( # type: ignore
            data_manager=data_manager,
            batch_size=batch_size,
            output_format="imzml",
            output_path=str(output_path),
        )
        .peak_pick(
            width=width,
            method=method,
            snr=snr,
            return_type=return_type,
            prominence=prominence,
            relheight=relheight,
            nbins=nbins,
            overlap=overlap,
        )
        .start()
    )


class TestPeakPick:
    """Test peak picking and measure its speed."""

    def test_peak_pick_is_invariant_to_intensity_scaling(self) -> None:
        mz = np.arange(21, dtype=np.float64)
        intensity = np.array(
            [0, 0, 0, 0, 1, 4, 1, 0, 0, 0, 0, 2, 8, 2, 0, 0, 0, 1, 5, 1, 0],
            dtype=np.float64,
        )
        lengths = np.array([intensity.size], dtype=np.uint32)

        base_mz, base_intensity, base_lengths = peak_picker(
            mz,
            intensity,
            lengths,
            width=3,
            snr=2.0,
        )
        scaled_mz, scaled_intensity, scaled_lengths = peak_picker(
            mz,
            intensity * 1e-6,
            lengths,
            width=3,
            snr=2.0,
        )

        np.testing.assert_array_equal(scaled_lengths, base_lengths)
        np.testing.assert_array_equal(scaled_mz, base_mz)
        np.testing.assert_allclose(scaled_intensity, base_intensity * 1e-6)

    @pytest.fixture(scope="class")
    def data_manager(self) -> MSDataManagerImzML:
        """prepare a data manager with raw spectra loaded for testing."""
        _require_imzml_pair(FILEPATH)
        mass_data = MassSpectrumSet()
        dm_raw = MSDataManagerImzML(mass_data, filepath=FILEPATH)
        dm_raw.load_head_data()
        return dm_raw

    @pytest.mark.parametrize("method", ["quantile", "sd", "diff", "mad"])
    @pytest.mark.parametrize("snr", [2.0])
    @pytest.mark.benchmark(timer=time.perf_counter)
    def test_peak_pick_benchmark(
        self,
        benchmark,
        data_manager: MSDataManagerImzML, # pylint: disable=redefined-outer-name
        method: str,
        snr: float,
        width: int = 5,
        prominence: float | None = None,
        relheight: float | None = None,
        nbins: int = 1,
        overlap: float = 0.5,
        return_type: str = "height",
        batch_size: int = 256,
    ) -> None:
        """Performance Test: Run peak picking benchmark."""

        dm_picked = benchmark.pedantic(
            run_peak_pick,
            args=(data_manager,),
            kwargs={
                "method": method,
                "width": width,
                "snr": snr,
                "return_type": return_type,
                "prominence": prominence,
                "relheight": relheight,
                "nbins": nbins,
                "overlap": overlap,
                "batch_size": batch_size,
            },
            rounds=ROUND,
            iterations=1,
            warmup_rounds=0)

        dm_picked.close()
