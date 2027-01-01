# Mass Spectrometry Data Structures

MassFlow works with three layers: a single spectrum, a collection of spectra in memory, and a data manager that reads and writes files. This page describes these layers and how they work together. Metadata is described in [MassFlow Metadata](./metadata.md).

## Overview

| Class | Import from | Purpose |
| --- | --- | --- |
| `Spectrum` | `massflow.module` | One spectrum: *m/z* values, intensities, and coordinates |
| `SpectrumImzML`, `SpectrumZarr` | `massflow.module` | Spectra that are read from an imzML or Zarr file when they are needed |
| `MassSpectrumSet` | `massflow.module` | Collection of spectra with access by index and by coordinates |
| `MSDataManager` | `massflow.data_manager` | Common base class of the spectrum managers |
| `MSDataManagerImzML` | `massflow.data_manager` | Reads and writes imzML data |
| `MSDataManagerZarr` | `massflow.data_manager` | Reads and writes spectra in the MassFlow Zarr format |

```mermaid
classDiagram
    Spectrum <|-- SpectrumImzML
    Spectrum <|-- SpectrumZarr
    MSDataManager <|-- MSDataManagerImzML
    MSDataManager <|-- MSDataManagerZarr
    MSDataManager --> MassSpectrumSet : ms
    MassSpectrumSet o-- Spectrum : contains
```

A data manager holds its collection in `dm.ms`. The collection holds the metadata in `dm.ms.meta`.

## Loading Data

```python
from massflow.data_manager import MSDataManagerImzML

dm = MSDataManagerImzML(filepath="data/example.imzML")
dm.load_head_data()

print(len(dm.ms))            # number of spectra
spectrum = dm.ms[0]          # first spectrum
print(spectrum.mz_list[:5])  # the values are read from the file here
```

`load_head_data()` reads the metadata and creates one entry per spectrum. The *m/z* values and intensities stay on disk until you access them, so even large datasets open quickly and use little memory.

For imzML data, `load_head_data()` also prints the metadata and one randomly selected spectrum. For Zarr data, call `dm.inspect_data()` to print the same information. `dm.inspect_data(10)` shows the spectrum with index 10 instead of a random one.

### Parameters of `MSDataManagerImzML`

| Parameter | Meaning |
| --- | --- |
| `filepath` | Path of the `.imzML` file. The `.ibd` file with the same name must be in the same folder. If `filepath` is omitted, the manager writes to temporary files that are deleted when it is closed |
| `target_locs` | Loads only a rectangular region: `([x1, y1], [x2, y2])`, with both corners included and in the coordinates of the file |
| `temp_dir` | Folder for the temporary files when `filepath` is omitted |
| `mz_dtype`, `intensity_dtype` | Data types for batches and for written files, default `np.float64` and `np.float32` |
| `ms` | Existing `MassSpectrumSet` to be filled. It is normally not needed because the manager creates its own |

`MSDataManagerZarr` accepts the same parameters. In addition, it has `mode` (`"r"` for reading, the default, or `"w"` for writing) and, for writing, `storage_mode`, `chunk_size`, `compute_tic`, and `compute_rms`. It opens stores with a `spectra` group: files written with `output_format="spectra_zarr"` and also ion-image Zarr files, which contain the spectra by default.

Close the manager with `dm.close()` when you no longer need it, or use a `with` block.

### Coordinates of imzML Files

Pixel coordinates in imzML files start at 1, but some programs write them from 0. MassFlow recognizes such files by a 0 in the x or y coordinates and adds 1 to x and y when it reads them. Loaded spectra and batches therefore always start at 1; z is not changed. `dm.source_zero_based` tells you whether the file itself starts at 0.

`target_locs` refers to the coordinates as they are stored in the file. If a region contains no pixel, a warning is logged and no spectra are loaded.

## Spectrum

A `Spectrum` can also be created from arrays:

```python
import numpy as np
from massflow.module import Spectrum

spectrum = Spectrum(
    mz_list=np.array([100.0, 200.0, 300.0]),
    intensity=np.array([1.0, 3.0, 2.0], dtype=np.float32),
    coordinate=[1, 1, 1],
)
```

| Member | Meaning |
| --- | --- |
| `mz_list`, `intensity` | Arrays of the same length; read from the file on first access |
| `x`, `y`, `z`, `get_coordinates()` | Position of the pixel |
| `len(spectrum)`, `spectrum[i]` | Number of points; *m/z* value and intensity of point `i` |
| `is_sorted()` | Whether the *m/z* values are in ascending order |
| `crop_range((min_mz, max_mz))` | Returns a new spectrum with the points in this range, including both limits. With `mode="update"`, the spectrum itself is changed |
| `clear_data()` | Releases the loaded values |

- The constructor does not sort. `sort_by_mz=True` (default) states that the data are already sorted. For unsorted data, pass `sort_by_mz=False`; setting `spectrum.sort_by_mz = True` afterward sorts the points.
- After `clear_data()`, spectra from imzML or Zarr are read from the file again on the next access. For a `Spectrum` created from arrays, the values are lost.
- In continuous data, all spectra use the same array for the shared *m/z* axis. Copy it before changing any values.

To plot spectra, see [Spectrum Visualization](./spectrum_visualization.md).

## MassSpectrumSet

```python
ms = dm.ms

first = ms[0]             # by index
some = ms[10:20]          # a list of spectra
pixel = ms[10, 8, 1]      # by coordinates x, y, z
pixel = ms[10, 8]         # by coordinates x, y

for spectrum in ms:
    print(spectrum.get_coordinates(), len(spectrum))
    break
```

- `ms[x, y]` uses the plane `z = 0` if the data contain it, and otherwise the first plane in the data. Use all three coordinates if the data have several planes.
- Coordinates without a spectrum raise a `KeyError`.
- `ms.add_spectrum(spectrum)` adds a spectrum. If there is already a spectrum with the same coordinates, it is replaced and the order stays the same.
- `ms.shared_mz_list` contains the shared *m/z* axis of continuous data and is `None` for processed data.

Not every position of the image has to contain a spectrum. The mask shows which positions are occupied:

```python
ms.plot_ms_mask()
```

<img src="https://s2.loli.net/2025/11/06/nOG2oBmLd715qup.png" alt="image-20251106120024072" style="zoom: 50%;" />

With `save_path="mask.png"`, the image is saved instead of displayed.

## Reading in Batches

Reading spectra one by one is slow for whole datasets. Use a generator that returns batches:

```python
for mz, intensity, lengths, coordinates in dm.flat_generator(batch_size=256):
    print(intensity.shape, lengths.shape, coordinates.shape)
    break
```

Both generators return the same four items for each batch:

| Item | `flat_generator()` | `matrix_generator()` |
| --- | --- | --- |
| `mz`, continuous data | Shared *m/z* axis | Shared *m/z* axis |
| `mz`, processed data | *m/z* values of all spectra, one after another | One row per spectrum |
| `intensity` | Intensities of all spectra, one after another | One row per spectrum |
| `lengths` | Number of points in each spectrum | Number of points in each spectrum |
| `coordinates` | One row per spectrum | One row per spectrum |

- In `matrix_generator()`, the rows of processed data are filled with zeros up to the longest spectrum of the batch.
- With `include_mz=False`, the *m/z* values of processed data are not read, and `mz` is `None`.
- The number of reading threads follows the concurrency budget; see [Concurrency Control](./concurrency.md).
- `target_locs` applies to the batches as well.

## Writing Data

In most cases, `Preprocessor` writes the output. Without any processing steps, it can also convert imzML data to another format:

```python
from massflow.preprocess import Preprocessor

converted = Preprocessor(
    data_manager=dm,
    output_format="spectra_zarr",
    output_path="output/example.zarr",
).start()
converted.close()
```

To write spectra yourself, pass batches to `write_flat_batch(intensity_flat, lengths, coordinates, mz_axis)`:

```python
import os
from massflow.data_manager import MSDataManagerImzML

os.makedirs("output", exist_ok=True)

with MSDataManagerImzML(filepath="output/copy.imzML") as target_dm:
    target_dm.copy_meta(dm)
    target_dm.ms.meta.continuous = dm.ms.meta.continuous
    target_dm.ms.meta.processed = dm.ms.meta.processed
    target_dm.ms.meta.profile_spectrum = dm.ms.meta.profile_spectrum
    target_dm.ms.meta.centroid_spectrum = dm.ms.meta.centroid_spectrum

    for mz, intensity, lengths, coordinates in dm.flat_generator():
        target_dm.write_flat_batch(intensity, lengths, coordinates, mz)

dm.close()
```

- imzML files are complete after `close()`. The output folder must exist. `MSDataManagerImzML` can also write single spectra with `add_spectrum(mz, intensity, coordinates)`. It does not compute the SHA-1 checksum of the `.ibd` file or the *m/z* range, base peak, and total ion current of each spectrum; the imzML file contains 0 in their place.
- For Zarr, open `MSDataManagerZarr` with `mode="w"` and call `finalize()` before closing; a file that has not been finalized cannot be read. Missing folders are created. Processed data may contain spectra without points; in continuous data, every spectrum must have as many points as the shared *m/z* axis. An example is given in [MassFlow Metadata](./metadata.md#copying-metadata-to-an-output).

### Exporting to imzML

`export_imzml` converts spectra Zarr data and the ion-image formats to imzML, for example to open the results in other programs:

```python
from massflow.data_manager import IonImageDataManagerZarr
from massflow.tools.export_imzml import export_imzml

with IonImageDataManagerZarr(filepath="data/example_ion_image.zarr", mode="r") as source:
    imzml_path = export_imzml(source, "output/exported.imzML")
```

- The function returns the path of the imzML file. Missing folders are created, and the source stays open.
- The spectrum type, polarity, and scan settings are taken from the source; other metadata are not included. As in every imzML file that MassFlow writes, the checksum and the statistics of the spectra are 0.
- `batch_size` (default `256`) is the number of spectra written at once. With `mask`, an array of shape `(height, width)`, only the pixels with a value other than 0 are exported.
- Ion-image data are first rearranged in a temporary file, which is as large as the intensities of the output. `temp_dir` sets its folder.
- An imzML file is also accepted as the source, but it cannot be overwritten.

## Ion-Image Managers

The classes above are organized by spectrum. Aligned data can also be stored by ion, which makes it fast to read the image of one *m/z* value. `IonImageDataManagerBinary`, `IonImageDataManagerH5`, and `IonImageDataManagerZarr` read these formats with `get_ion_image()`, `get_ion_vector()`, and `get_ion_block()`. See [Loading and Plotting Ion Images](./ion_image_visualization.md).
