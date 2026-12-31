import time
from typing import Optional
from pathlib import Path

import pytest
import numpy as np
from massflow.tools.logger import get_logger
from massflow.module import MassSpectrumSet
from massflow.data_manager import MSDataManagerImzML
from massflow.preprocess.preprocessor import Preprocessor

logger = get_logger("massflow.test_peak_alignment")

FILEPATH = Path("./data/picked.imzML")
ROUND = 1


def _require_imzml_pair(path: Path) -> None:
    if not path.exists() or not path.with_suffix(".ibd").exists():
        pytest.skip(f"Missing real imzML test data: {path} and matching .ibd")


def run_alignment_task(
    dm: MSDataManagerImzML,
    units: str,
    binfun: str,
    binratio: int,
    tolerance: Optional[float] = None,
) -> MSDataManagerImzML:

    aligned_manager = (
        Preprocessor(
            data_manager=dm,
            output_format="imzml"
        )
        .peak_align(
            units=units,
            binfun=binfun,
            binratio=binratio,
            tolerance=tolerance,
        )
        .start()
    )

    return aligned_manager # type: ignore


def validate_align_result(
    result_manager: MSDataManagerImzML, original_manager: MSDataManagerImzML
):
    """Validate the rationality of alignment results"""

    assert len(result_manager.ms) == len(original_manager.ms), "Spectrum count mismatch"

    ref_mz = result_manager.ms[0].mz_list
    assert ref_mz is not None, "Reference m/z axis is None"
    for i, spectrum in enumerate(result_manager.ms):
        assert np.array_equal(
            spectrum.mz_list, ref_mz
        ), f"Spectrum {i} has different m/z axis"

    for i, spectrum in enumerate(result_manager.ms):
        intensity = spectrum.intensity
        assert intensity is not None, f"Spectrum {i} has None intensity"
        assert intensity.shape == ref_mz.shape, f"Spectrum {i} intensity shape mismatch"
        assert np.all(
            np.isfinite(intensity)
        ), f"Spectrum {i} contains NaN or Inf values"

        # Free memory to prevent OOM
        spectrum.clear_data()

    logger.info(
        f"Validation passed: {len(result_manager.ms)} spectra aligned to {len(ref_mz)} peaks"
    )


class TestPeakAlignment:
    """test peak alignment functionality"""
    @pytest.fixture(scope="class")
    def data_manager(self) -> MSDataManagerImzML:
        _require_imzml_pair(FILEPATH)
        mass_data = MassSpectrumSet()
        dm = MSDataManagerImzML(mass_data, filepath=FILEPATH)
        dm.load_head_data()
        return dm

    @pytest.mark.parametrize("units, tolerance", [("ppm", None)])
    @pytest.mark.parametrize("binfun", ["median"])
    @pytest.mark.parametrize("binratio", [2])
    @pytest.mark.benchmark(timer=time.perf_counter)
    def test_peak_alignment_benchmark(
        self,
        benchmark,
        data_manager: MSDataManagerImzML,
        units: str,
        tolerance: Optional[float],
        binfun: str,
        binratio: int,
    ) -> None:
        """
        Performance Test: Run peak alignment benchmark.
        """
        dm_align = benchmark.pedantic(
            run_alignment_task,
            args=(data_manager, units, binfun, binratio, tolerance),
            rounds=ROUND,
            iterations=1,
            warmup_rounds=0,
        )

        dm_align.close()

    @pytest.mark.parametrize("units, tolerance", [("ppm", None)])
    @pytest.mark.parametrize("binfun", ["median"])
    @pytest.mark.parametrize("binratio", [2])
    def test_peak_alignment_validation(
        self,
        data_manager: MSDataManagerImzML,
        units: str,
        tolerance: Optional[float],
        binfun: str,
        binratio: int,
    ) -> None:
        """
        Functional Test: Verify the correctness of peak alignment results.
        """

        aligned_manager = run_alignment_task(data_manager, units, binfun, binratio, tolerance)
        validate_align_result(aligned_manager, data_manager)
        aligned_manager.close()
