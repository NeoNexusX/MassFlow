# MassFlow 元数据

元数据描述的是整份数据的信息，例如图像尺寸、像素大小、谱图类型和仪器型号，它与谱图本身分开保存。读取数据后，可以通过 `dm.ms.meta` 访问元数据。

## 元数据类

| 类 | 模块 | 作用 |
| --- | --- | --- |
| `MetaDataBase` | `massflow.module.ms_meta_data` | 各种格式共用的字段、校验和字典式访问 |
| `MetaDataImzMl` | `massflow.module.ms_meta_data_imzml` | imzML 数据的元数据 |
| `MetaDataZarr` | `massflow.module.ms_meta_data_zarr` | MassFlow Zarr 数据的元数据 |

这三个类也可以直接从 `massflow.module` 导入。

```mermaid
classDiagram
    MetaDataBase <|-- MetaDataImzMl
    MetaDataBase <|-- MetaDataZarr
```

通常不需要自己创建这些对象。数据管理器会创建对应的元数据对象，并在读取数据时填入内容：`MSDataManagerImzML` 从 `.imzML` 文件中读取，`MSDataManagerZarr` 从 Zarr 文件的 `metadata` 组中读取。元数据类本身不接受文件路径。

## 读取元数据

```python
from massflow.data_manager import MSDataManagerImzML

with MSDataManagerImzML(filepath="data/example.imzML") as dm:
    dm.load_head_data()
    meta = dm.ms.meta

    print(meta)
    print(meta.max_count_of_pixels_x, meta.max_count_of_pixels_y)
    print(meta.pixel_size_x, meta.pixel_size_y)
```

谱图 Zarr 使用 `MSDataManagerZarr(filepath="data/example.zarr")`，用法相同。离子图管理器中只有 `IonImageDataManagerZarr` 提供元数据，通过 `dm.meta` 访问；Binary 和 H5 格式不保存元数据。

## 字段说明

| 字段 | 含义 |
| --- | --- |
| `name`、`version` | 数据集名称和元数据版本 |
| `max_count_of_pixels_x`、`max_count_of_pixels_y` | 图像的宽和高，单位为像素 |
| `pixel_size_x`、`pixel_size_y` | 像素大小，单位为 µm，仅在文件提供时存在 |
| `mask` | 形状为 `(height, width)` 的二维数组，有谱图的位置为 `1`，其余为 `0` |
| `continuous`、`processed` | 所有谱图共享一条 *m/z* 轴，还是每条谱图有各自的 *m/z* 轴 |
| `profile_spectrum`、`centroid_spectrum` | 谱图类型 |
| `scan_type`、`scan_direction`、`line_scan_direction`、`scan_pattern` | 采集时的扫描设置，用短名称表示，例如 `horizontal_line`、`flyback` |
| `absolute_position_offset_x`、`absolute_position_offset_y` | 图像的位置偏移 |
| `source`、`analyzer`、`detector` | 离子源、质量分析器和检测器，使用文件中的名称 |
| `instrument_model` | 仪器型号，不会从 imzML 文件中读取 |
| `ms1_spectrum`、`msn_spectrum` | 谱图的 MS 级别，从 imzML 文件中只读取 `ms1_spectrum` |
| `spectrum_count_num` | 谱图数量，在写出 Zarr 文件时设置 |

`print(meta)` 会列出所有有值的字段，并在字段名前加上 `meta_`。在 Python 中访问时不带这个前缀：打印结果中的 `meta_pixel_size_x: 100.0` 对应 `meta.pixel_size_x`。数组只显示形状。

成对的标志中只有符合实际情况的一个为 `True`，另一个为 `None`，而不是 `False`，因此不会打印。例如，质心型数据会显示 `meta_centroid_spectrum: True`，不会出现 `profile_spectrum` 这一行。

## 访问和修改字段

字段可以作为属性读取，也可以像字典一样读取：

```python
print(meta.name)
print(meta["name"])
print(meta.get("instrument_model", "unknown"))
print(list(meta.keys()))
print(meta.to_dict())
```

此外还支持 `items()`、`values()`、`len(meta)` 和迭代。

字段还按照它们在 imzML 文件头中所属的部分分组。`sections()` 列出所有分组，`get_section()` 返回某一组中有值的字段。不属于任何部分的字段（例如 `name`）归入 `other` 组：

```python
print(meta.sections())
print(meta.get_section("scanSettingsList"))
```

也可以直接创建元数据，例如在自己写文件时：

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

设置字段时遵循以下规则：

- `version` 必须大于 0，否则抛出 `ValueError`。
- `mask` 必须是二维 NumPy 数组，否则抛出 `TypeError`。
- 对存储方式标志、谱图类型标志、扫描设置以及 `source`、`analyzer`、`detector` 赋值 `None` 会清除该值；对其他字段赋值 `None` 不起作用，原值会保留。

## 把元数据复制到输出

自己写新文件时，可以用 `target_dm.copy_meta(source_dm)` 从源数据复制元数据。`mask`、谱图数量、存储方式标志（`continuous`、`processed`）和谱图类型标志不会被复制，因为处理过程可能会改变它们。写出 Zarr 时，存储方式标志和谱图数量由程序自动设置，谱图类型需要自行设置：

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

`MSDataManagerZarr.copy_meta()` 可以从任意谱图管理器复制；`MSDataManagerImzML.copy_meta()` 只能从另一个 imzML 管理器复制，来源不同时只记录警告，不复制任何内容。用 `add_metadata()` 补充的信息不会被复制。

使用 `Preprocessor` 时，输出的元数据由程序自动处理。

## 各格式保存的内容

- **Zarr**：所有单值字段保存为 `metadata` 组的属性，如果有 `mask`，则保存为数组。图像尺寸取自元数据，元数据中没有时由最大坐标得出。对已经写好的文件，可以用 `dm.add_metadata({"operator": "A"})` 补充其他单值信息，重新打开文件后用 `meta.get("operator")` 读取。详见 [Zarr 格式规范](./zarr_schema.md)。
- **imzML**：保存图像尺寸（即写入的最大坐标）、谱图类型、存储方式和扫描设置。像素大小、位置偏移和仪器信息**不会**写入文件。如果之后还需要这些信息，请把结果保存为 Zarr，或保留原始文件。
