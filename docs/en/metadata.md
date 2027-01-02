# MassFlow Metadata

Metadata describes a dataset as a whole: image size, pixel size, spectrum type, instrument model, and so on. It is stored separately from the spectra. After a dataset has been loaded, its metadata is available as `dm.ms.meta`.

## Metadata Classes

| Class | Module | Purpose |
| --- | --- | --- |
| `MetaDataBase` | `massflow.module.ms_meta_data` | Fields shared by all formats, validation, and dictionary-style access |
| `MetaDataImzMl` | `massflow.module.ms_meta_data_imzml` | Metadata of imzML data |
| `MetaDataZarr` | `massflow.module.ms_meta_data_zarr` | Metadata of MassFlow Zarr data |

All three classes can also be imported from `massflow.module`.

```mermaid
classDiagram
    MetaDataBase <|-- MetaDataImzMl
    MetaDataBase <|-- MetaDataZarr
```

You rarely need to create these objects yourself. A data manager creates the matching metadata object and fills it when the data are loaded: `MSDataManagerImzML` reads the values from the `.imzML` file, and `MSDataManagerZarr` reads them from the `metadata` group of the Zarr file. The metadata classes themselves do not accept a file path.

## Reading Metadata

```python
from massflow.data_manager import MSDataManagerImzML

with MSDataManagerImzML(filepath="data/example.imzML") as dm:
    dm.load_head_data()
    meta = dm.ms.meta

    print(meta)
    print(meta.max_count_of_pixels_x, meta.max_count_of_pixels_y)
    print(meta.pixel_size_x, meta.pixel_size_y)
```

For spectra Zarr, use `MSDataManagerZarr(filepath="data/example.zarr")` in the same way. Of the ion-image managers, only `IonImageDataManagerZarr` provides metadata, as `dm.meta`; the Binary and H5 formats do not store it.

## Fields

| Field | Meaning |
| --- | --- |
| `name`, `version` | Name of the dataset and version of the metadata |
| `max_count_of_pixels_x`, `max_count_of_pixels_y` | Image width and height in pixels |
| `pixel_size_x`, `pixel_size_y` | Pixel size in µm, if the file provides it |
| `mask` | Two-dimensional array with the shape `(height, width)`: `1` where a spectrum exists, `0` elsewhere |
| `continuous`, `processed` | Whether all spectra share one *m/z* axis or each spectrum has its own |
| `profile_spectrum`, `centroid_spectrum` | Type of the spectra |
| `scan_type`, `scan_direction`, `line_scan_direction`, `scan_pattern` | Scan settings of the acquisition as short names, for example `horizontal_line` or `flyback` |
| `absolute_position_offset_x`, `absolute_position_offset_y` | Position offset of the image |
| `source`, `analyzer`, `detector` | Ion source, mass analyzer, and detector, with the names used in the file |
| `instrument_model` | Instrument model; not read from imzML files |
| `ms1_spectrum`, `msn_spectrum` | MS level of the spectra; only `ms1_spectrum` is read from imzML files |
| `spectrum_count_num` | Number of spectra, set when a Zarr file is written |

`print(meta)` lists every field that has a value and adds `meta_` in front of its name. In Python, use the name without this prefix: the line `meta_pixel_size_x: 100.0` belongs to `meta.pixel_size_x`. Arrays are shown only by their shape.

In each pair of flags, only the one that applies is `True`. The other one is `None`, not `False`, and is therefore not printed. For example, centroid data show `meta_centroid_spectrum: True` and no line for `profile_spectrum`.

## Accessing and Changing Values

Fields can be read as attributes or like the entries of a dictionary:

```python
print(meta.name)
print(meta["name"])
print(meta.get("instrument_model", "unknown"))
print(list(meta.keys()))
print(meta.to_dict())
```

`items()`, `values()`, `len(meta)`, and iteration are available as well.

The fields are also grouped by the part of the imzML header that they come from. `sections()` lists the groups, and `get_section()` returns the fields of one group that have a value. Fields without such a part, for example `name`, belong to the group `other`:

```python
print(meta.sections())
print(meta.get_section("scanSettingsList"))
```

Metadata can also be created directly, for example when you write a file yourself:

```python
from massflow.module import MetaDataImzMl

meta = MetaDataImzMl(
    name="example",
    max_count_of_pixels_x=227,
    max_count_of_pixels_y=93,
    pixel_size_x=100.0,
    pixel_size_y=100.0,
)
meta.profile_spectrum = True
meta.continuous = True
```

The following rules apply when values are set:

- `version` must be greater than 0; otherwise, a `ValueError` is raised.
- `mask` must be a two-dimensional NumPy array; otherwise, a `TypeError` is raised.
- `None` clears a storage flag, a spectrum type flag, a scan setting, or one of the fields `source`, `analyzer`, and `detector`. For all other fields, assigning `None` has no effect and the previous value is kept.

## Copying Metadata to an Output

When you write a new file yourself, copy the metadata from the source with `target_dm.copy_meta(source_dm)`. The mask, the number of spectra, the storage flags (`continuous`, `processed`), and the spectrum type flags are not copied because processing can change them. The Zarr writer sets the storage flags and the number of spectra itself; the spectrum type must be set explicitly:

```python
from massflow.data_manager import MSDataManagerImzML, MSDataManagerZarr

with MSDataManagerImzML(filepath="data/example.imzML") as source_dm:
    source_dm.load_head_data()

    with MSDataManagerZarr(filepath="output/example_copy.zarr", mode="w") as target_dm:
        target_dm.copy_meta(source_dm)
        target_dm.ms.meta.profile_spectrum = source_dm.ms.meta.profile_spectrum
        target_dm.ms.meta.centroid_spectrum = source_dm.ms.meta.centroid_spectrum

        for mz, intensity, lengths, coordinates in source_dm.flat_generator():
            target_dm.write_flat_batch(intensity, lengths, coordinates, mz)
        target_dm.finalize()
```

`MSDataManagerZarr.copy_meta()` accepts any spectrum manager as the source. `MSDataManagerImzML.copy_meta()` copies only from another imzML manager; for a different source, it logs a warning and copies nothing. Values added with `add_metadata()` are not copied.

`Preprocessor` takes care of all this for its own output.

## What Is Saved in Each Format

- **Zarr** stores all single values as attributes of the `metadata` group and the mask, if there is one, as an array. The image size is taken from the metadata; if it is missing there, it is derived from the largest coordinates. Additional single values can be added to a finished file with `dm.add_metadata({"operator": "A"})` and, after the file has been opened again, read with `meta.get("operator")`.
- **imzML** stores the image size (the largest coordinates that were written), the spectrum type, the storage type, and the scan settings. The pixel size, the position offset, and the information about the instrument are **not** written. If you need them later, save the result as Zarr or keep the original file.
