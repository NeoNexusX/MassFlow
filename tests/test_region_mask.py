"""Regression coverage for the output paths of region masks."""

from pathlib import Path

import numpy as np
import pytest

from massflow.data_manager import (
    IonImageDataManagerBinary,
    IonImageDataManagerH5,
    IonImageDataManagerZarr,
    MSDataManagerZarr,
)
from massflow.segmentation.region_mask import apply_region_mask


@pytest.fixture
def binary_source(tmp_path):
    with IonImageDataManagerBinary(
        tmp_path / "source.bin", mode="w", width=2, height=2, temp_dir=tmp_path
    ) as source:
        source.write_flat_batch(
            intensity_flat=np.array([1, 2, 3, 4, 5, 6, 7, 8], dtype=np.float32),
            lengths=np.array([2, 2, 2, 2]),
            coordinates=np.array([[1, 1], [2, 1], [1, 2], [2, 2]]),
            mz_axis=np.array([100.0, 200.0]),
        )
        source.finalize()
        yield source


@pytest.mark.parametrize("path_kind", ["same", "relative", "symlink", "hardlink"])
def test_binary_mask_rejects_source_alias(
    binary_source, tmp_path, monkeypatch, path_kind
):
    source_path = binary_source.filepath
    original = source_path.read_bytes()
    if path_kind == "same":
        output_path = source_path
    elif path_kind == "relative":
        monkeypatch.chdir(tmp_path)
        output_path = Path("source.bin")
    else:
        output_path = tmp_path / "alias.bin"
        if path_kind == "symlink":
            output_path.symlink_to(source_path)
        else:
            output_path.hardlink_to(source_path)

    with pytest.raises(ValueError, match="must not overwrite the source"):
        apply_region_mask(binary_source, np.ones((2, 2), dtype=bool), output_path)

    assert source_path.read_bytes() == original
    np.testing.assert_array_equal(
        binary_source.get_ion_block(0, 2), [[1, 3, 5, 7], [2, 4, 6, 8]]
    )


def test_binary_mask_writes_distinct_output(binary_source, tmp_path):
    original = binary_source.filepath.read_bytes()
    with apply_region_mask(
        binary_source,
        np.array([[True, False], [False, True]]),
        tmp_path / "masked.bin",
    ) as output:
        np.testing.assert_array_equal(output.coordinates, [[1, 1], [2, 2]])
        np.testing.assert_array_equal(output.get_ion_block(0, 2), [[1, 7], [2, 8]])
    assert binary_source.filepath.read_bytes() == original


@pytest.mark.parametrize(
    "manager_type, source_name, output_name",
    [
        (MSDataManagerZarr, "source.zarr", "source.zarr"),
        (MSDataManagerZarr, "source.zarr", "source"),
        (MSDataManagerZarr, "source.zarr", "alias.zarr"),
        (IonImageDataManagerZarr, "source.zarr", "source.zarr"),
        (IonImageDataManagerZarr, "source.zarr", "source"),
        (IonImageDataManagerZarr, "source.zarr", "alias.zarr"),
        (IonImageDataManagerH5, "source.h5", "source.h5"),
        (IonImageDataManagerH5, "source.h5", "alias.h5"),
    ],
)
def test_mask_leaves_its_source_untouched(
    tmp_path, manager_type, source_name, output_name
):
    source_path = tmp_path / source_name
    size = {} if manager_type is MSDataManagerZarr else {"width": 2, "height": 2}
    with manager_type(
        filepath=source_path, mode="w", temp_dir=tmp_path, **size
    ) as writer:
        writer.write_flat_batch(
            intensity_flat=np.array([1, 2, 3, 4, 5, 6, 7, 8], dtype=np.float32),
            lengths=np.array([2, 2, 2, 2]),
            coordinates=np.array([[1, 1, 1], [2, 1, 1], [1, 2, 1], [2, 2, 1]]),
            mz_axis=np.array([100.0, 200.0]),
        )
        writer.finalize()
    output_path = tmp_path / output_name
    if output_name.startswith("alias"):
        output_path.symlink_to(source_path, target_is_directory=source_path.is_dir())

    with manager_type(filepath=source_path, mode="r") as source:
        with pytest.raises(ValueError, match="must not overwrite the source"):
            apply_region_mask(source, np.array([[1, 0], [0, 1]]), output_path)

    with manager_type(filepath=source_path, mode="r") as source:
        if manager_type is MSDataManagerZarr:
            intensity = next(source.flat_generator())[1]
            np.testing.assert_array_equal(intensity, np.arange(1, 9))
        else:
            np.testing.assert_array_equal(
                np.asarray(source.get_ion_block(0, 2)).reshape(2, 4),
                [[1, 3, 5, 7], [2, 4, 6, 8]],
            )


def test_zarr_mask_writes_small_arrays_in_single_chunk(tmp_path):
    import zarr

    n_ions = 40_000  # >256 KB for mz/offsets/mean_spectrum
    mz_axis = np.linspace(100.0, 500.0, n_ions, dtype=np.float64)
    coords = np.array([[1, 1, 1], [2, 1, 1], [1, 2, 1], [2, 2, 1]], dtype=np.uint32)
    intensity = np.ones(4 * n_ions, dtype=np.float32)
    lengths = np.full(4, n_ions, dtype=np.uint32)

    with IonImageDataManagerZarr(
        tmp_path / "source.zarr",
        mode="w",
        width=2,
        height=2,
        temp_dir=tmp_path / "tmp",
        shared_mz_axis=mz_axis,
        include_spectra=False,
    ) as source:
        source.write_flat_batch(intensity, lengths, coords, mz_axis)
        source.finalize()
        with apply_region_mask(
            source,
            np.array([[True, False], [False, True]]),
            tmp_path / "masked.zarr",
        ) as masked:
            root = zarr.open_group(str(masked.filepath), mode="r")
            for path in (
                "axes/coordinates",
                "axes/mz",
                "ion_image/offsets",
                "stats/mean_spectrum",
                "metadata/mask",
            ):
                arr = root[path]
                assert arr.nchunks == 1, path
                assert arr.chunks == arr.shape, path
