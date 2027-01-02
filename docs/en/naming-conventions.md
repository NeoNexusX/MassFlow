# MassFlow Naming Conventions

This page describes the names used in the MassFlow source code. Follow them when you extend MassFlow or write examples.

## General Rules

- Choose names that describe the meaning, and avoid abbreviations that are not common in mass spectrometry. For example, use `source_dm` and `aligned_dm`, not `tmp1` and `val2`.
- Reuse the names that already exist for the same thing. Do not introduce a second name for an existing parameter or operation.
- Use single letters only for loop indices and in short formulas.

## Python Names

| Kind | Style | Examples |
| --- | --- | --- |
| Modules, functions, methods, parameters, variables | `snake_case` | `ms_data_manager_imzml.py`, `load_head_data`, `mz_axis` |
| Classes | `PascalCase` | `MassSpectrumSet`, `MSDataManagerImzML`, `IonImageDataManagerH5` |
| Constants | `ALL_CAPS` | `ZARR_MODE_CONTINUOUS`, `ZARR_FORMAT_VERSION` |
| Internal names | Leading underscore | `_reader`, `_queue`, `_require_reader` |

- Abbreviations in class names keep their usual form: `MS`, `ImzML`, `H5`, `Zarr`. The metadata class `MetaDataImzMl` is an exception; keep its spelling.
- Functions that call Numba-compiled algorithms end in `_numba`, and compiled functions usually end in `_jit`. The names of the preprocessing methods also end in `_numba`, for example `"gaussian_numba"`.
- Do not use internal names from other modules. Import public names from the packages, for example `from massflow.data_manager import MSDataManagerImzML`.

## Class Names

| Task | Classes |
| --- | --- |
| Single spectrum | `Spectrum`, `SpectrumImzML`, `SpectrumZarr` |
| Collection of spectra | `MassSpectrumSet` |
| Pixel coordinates | `PixelCoordinates` |
| Reading and writing spectra | `MSDataManager`, `MSDataManagerImzML`, `MSDataManagerZarr` |
| Reading and writing ion images | `IonImageDataManager`, `IonImageDataManagerBinary`, `IonImageDataManagerH5`, `IonImageDataManagerZarr` |
| Metadata | `MetaDataBase`, `MetaDataImzMl`, `MetaDataZarr` |
| Preprocessing | `Preprocessor`, `FlatPreprocess` |
| Segmentation | `SegmentationPipeline`, `UmapKmeansResult` |

A class for a new file format takes the name of the base class followed by the name of the format, as in `MSDataManagerZarr`.

## Methods

Names of methods start with a verb:

| Name | Meaning |
| --- | --- |
| `load_head_data()` | Load the metadata and prepare the spectra for reading |
| `flat_generator()`, `matrix_generator()` | Return the spectra in batches |
| `write_flat_batch()`, `add_spectrum()` | Write a batch or a single spectrum |
| `get_ion_image()`, `get_ion_vector()`, `get_ion_block()` | Read ion images from an ion-image manager |
| `read_ion_image()`, `plot_ion_image()` | Read or plot an ion image from any supported manager |
| `finalize()` | Complete the output file |
| `close()` | Close files and release resources |

## Parameters and Variables

| Name | Meaning |
| --- | --- |
| `dm`, `data_manager` | Data manager |
| `mz`, `mz_list`, `mz_axis` | *m/z* values; `mz_axis` is an axis shared by all spectra |
| `intensity`, `intensity_flat` | Intensities; `_flat` means that the values of several spectra follow one another |
| `lengths` | Number of points in each spectrum |
| `coordinates` | Pixel coordinates in the order `x, y, z` |
| `batch_size`, `temp_dir`, `output_path` | Batch size, folder for temporary files, path of the result |

The order of these arguments is not the same everywhere. For example, the batch generators return `mz, intensity, lengths, coordinates`, while `write_flat_batch()` takes `intensity_flat, lengths, coordinates, mz_axis`. Check the signature or pass the arguments by name.

## Metadata Fields

Fields have no prefix: `meta.pixel_size_x`, `meta.continuous`, `meta.profile_spectrum`. `print(meta)` adds `meta_` to each name, but this prefix is not part of the Python name. See [MassFlow Metadata](./metadata.md).

## Names in Files

- **Zarr:** The groups are named `metadata`, `axes`, `spectra`, `ion_image`, and `stats`. The arrays are named `intensity`, `offsets`, `coordinates`, `mz`, `mask`, `mean_spectrum`, `tic`, and `rms`. See [MassFlow MSI Zarr Schema](./zarr_schema.md).
- **H5:** The datasets are named `mz_axis`, `coordinates`, and `ion_images`. The attributes `width`, `height`, `n_ions`, and `n_pixels` describe the dimensions.
- **Storage type:** `continuous` means that all spectra share one *m/z* axis; `processed` means that each spectrum has its own.
- **File access:** Managers that can write use `mode="r"` or `mode="w"`.
