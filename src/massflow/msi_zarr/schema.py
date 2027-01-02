"""Schema definitions for the MassFlow MSI Zarr format."""

from typing import Literal


ZARR_FORMAT_NAME = "massflow.msi_zarr"
ZARR_FORMAT_VERSION = "1.1"
ZARR_MODE_CONTINUOUS: Literal["continuous"] = "continuous"
ZARR_MODE_PROCESSED: Literal["processed"] = "processed"
ZARR_MODE_AUTO: Literal["auto"] = "auto"
ZarrStorageMode = Literal["continuous", "processed"]
ZarrWriteMode = Literal["auto", "continuous", "processed"]
ZarrRowAxis = Literal["pixel", "ion"]
ZARR_GROUP_ION_IMAGE = "ion_image"
ZARR_GROUP_SPECTRA = "spectra"


def single_chunk_shape(shape: tuple[int, ...]) -> tuple[int, ...]:
    """Return a single-chunk shape covering the entire array (min 1 per axis)."""
    return tuple(max(1, int(dim)) for dim in shape)
