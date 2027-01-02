# 质谱数据结构

MassFlow 的数据分为三层：单条谱图、内存中的谱图集合，以及负责读写文件的数据管理器。本文介绍这三层结构以及它们之间的关系。元数据见 [MassFlow 元数据](./metadata.md)。

## 总体概览

| 类 | 导入位置 | 作用 |
| --- | --- | --- |
| `Spectrum` | `massflow.module` | 单条谱图：*m/z*、强度和坐标 |
| `SpectrumImzML`、`SpectrumZarr` | `massflow.module` | 需要时才从 imzML 或 Zarr 文件读取内容的谱图 |
| `MassSpectrumSet` | `massflow.module` | 谱图集合，可按序号或坐标访问 |
| `MSDataManager` | `massflow.data_manager` | 谱图管理器的公共基类 |
| `MSDataManagerImzML` | `massflow.data_manager` | 读写 imzML 数据 |
| `MSDataManagerZarr` | `massflow.data_manager` | 读写 MassFlow Zarr 格式的谱图 |

```mermaid
classDiagram
    Spectrum <|-- SpectrumImzML
    Spectrum <|-- SpectrumZarr
    MSDataManager <|-- MSDataManagerImzML
    MSDataManager <|-- MSDataManagerZarr
    MSDataManager --> MassSpectrumSet : ms
    MassSpectrumSet o-- Spectrum : contains
```

数据管理器通过 `dm.ms` 提供谱图集合，集合通过 `dm.ms.meta` 提供元数据。

## 读取数据

```python
from massflow.data_manager import MSDataManagerImzML

dm = MSDataManagerImzML(filepath="data/example.imzML")
dm.load_head_data()

print(len(dm.ms))            # 谱图数量
spectrum = dm.ms[0]          # 第一条谱图
print(spectrum.mz_list[:5])  # 此时才从文件中读取数值
```

`load_head_data()` 读取元数据，并为每条谱图建立一个条目。*m/z* 和强度在访问之前一直留在磁盘上，因此即使数据很大，也能很快打开，占用的内存也很少。

对于 imzML 数据，`load_head_data()` 还会打印元数据和一条随机选取的谱图。对于 Zarr 数据，可以调用 `dm.inspect_data()` 打印同样的信息。`dm.inspect_data(10)` 显示序号为 10 的谱图，而不是随机选取。

### `MSDataManagerImzML` 的参数

| 参数 | 含义 |
| --- | --- |
| `filepath` | `.imzML` 文件路径，同名的 `.ibd` 文件必须在同一文件夹中。不填写时，数据会写入临时文件，关闭管理器时自动删除 |
| `target_locs` | 只读取一个矩形区域：`([x1, y1], [x2, y2])`，包含两个角点，使用文件中的坐标 |
| `temp_dir` | 不填写 `filepath` 时，临时文件所在的文件夹 |
| `mz_dtype`、`intensity_dtype` | 分批读取和写文件时使用的数据类型，默认为 `np.float64` 和 `np.float32` |
| `ms` | 需要填充的已有 `MassSpectrumSet`。管理器会自动创建，通常不需要设置 |

`MSDataManagerZarr` 接受同样的参数，另外还有 `mode`（默认 `"r"` 为读取，`"w"` 为写入），以及用于写入的 `storage_mode`、`chunk_size`、`compute_tic` 和 `compute_rms`。它可以打开含有 `spectra` 组的文件，包括用 `output_format="spectra_zarr"` 写出的文件，以及离子图 Zarr 文件（默认同时保存谱图）。

不再使用时，请调用 `dm.close()` 关闭管理器，或者使用 `with` 语句。

### imzML 文件的坐标

imzML 文件的像素坐标从 1 开始，但有些程序写出的坐标从 0 开始。只要 x 或 y 中出现 0，MassFlow 就按从 0 开始处理，读取时把 x 和 y 都加 1。因此读取到的谱图和批次总是从 1 开始，z 保持不变。`dm.source_zero_based` 表示文件本身的坐标是否从 0 开始。

`target_locs` 使用文件中保存的坐标。如果区域内没有像素，程序会记录警告，不读取任何谱图。

## Spectrum

也可以直接用数组创建 `Spectrum`：

```python
import numpy as np
from massflow.module import Spectrum

spectrum = Spectrum(
    mz_list=np.array([100.0, 200.0, 300.0]),
    intensity=np.array([1.0, 3.0, 2.0], dtype=np.float32),
    coordinate=[1, 1, 1],
)
```

| 成员 | 含义 |
| --- | --- |
| `mz_list`、`intensity` | 长度相同的两个数组，首次访问时从文件读取 |
| `x`、`y`、`z`、`get_coordinates()` | 像素位置 |
| `len(spectrum)`、`spectrum[i]` | 数据点数量；第 `i` 个点的 *m/z* 和强度 |
| `is_sorted()` | *m/z* 是否按升序排列 |
| `crop_range((min_mz, max_mz))` | 返回只包含该范围（含两端）的新谱图；设置 `mode="update"` 时直接修改当前谱图 |
| `clear_data()` | 释放已读取的数值 |

- 创建时不会排序。`sort_by_mz=True`（默认）表示传入的数据已经排好序。如果数据没有排序，请传入 `sort_by_mz=False`，之后设置 `spectrum.sort_by_mz = True` 即可完成排序。
- 调用 `clear_data()` 后，来自 imzML 或 Zarr 的谱图会在下次访问时重新读取；用数组创建的 `Spectrum` 则会丢失数值。
- continuous 数据的所有谱图使用同一个共享 *m/z* 轴数组，修改之前请先复制。

绘制谱图的方法见 [谱图可视化](./spectrum_visualization.md)。

## MassSpectrumSet

```python
ms = dm.ms

first = ms[0]             # 按序号
some = ms[10:20]          # 返回谱图列表
pixel = ms[10, 8, 1]      # 按坐标 x, y, z
pixel = ms[10, 8]         # 按坐标 x, y

for spectrum in ms:
    print(spectrum.get_coordinates(), len(spectrum))
    break
```

- `ms[x, y]` 在数据包含 `z = 0` 平面时使用该平面，否则使用数据中的第一个平面。如果数据有多个平面，请使用三个坐标。
- 访问没有谱图的坐标会抛出 `KeyError`。
- `ms.add_spectrum(spectrum)` 用于添加谱图。如果相同坐标处已有谱图，则替换原来的谱图，顺序保持不变。
- `ms.shared_mz_list` 是 continuous 数据的共享 *m/z* 轴；processed 数据为 `None`。

图像中并非每个位置都有谱图，可以用掩码查看哪些位置有数据：

```python
ms.plot_ms_mask()
```

<img src="https://s2.loli.net/2025/11/06/nOG2oBmLd715qup.png" alt="image-20251106120024072" style="zoom: 50%;" />

设置 `save_path="mask.png"` 时，图像会保存到文件，而不是显示出来。

## 分批读取

处理整份数据时，逐条读取谱图比较慢，应使用分批返回数据的生成器：

```python
for mz, intensity, lengths, coordinates in dm.flat_generator(batch_size=256):
    print(intensity.shape, lengths.shape, coordinates.shape)
    break
```

两个生成器每批都返回四项内容：

| 内容 | `flat_generator()` | `matrix_generator()` |
| --- | --- | --- |
| `mz`，continuous 数据 | 共享 *m/z* 轴 | 共享 *m/z* 轴 |
| `mz`，processed 数据 | 所有谱图的 *m/z* 依次连接 | 每条谱图一行 |
| `intensity` | 所有谱图的强度依次连接 | 每条谱图一行 |
| `lengths` | 每条谱图的数据点数量 | 每条谱图的数据点数量 |
| `coordinates` | 每条谱图一行 | 每条谱图一行 |

- `matrix_generator()` 处理 processed 数据时，会用 0 把每行补到该批次中最长谱图的长度。
- 设置 `include_mz=False` 时不读取 processed 数据的 *m/z*，返回的 `mz` 为 `None`。
- 读取线程数由并发预算决定，见 [并发控制](./concurrency.md)。
- `target_locs` 对分批读取同样有效。

## 写出数据

多数情况下由 `Preprocessor` 写出结果。不添加任何处理步骤时，也可以用它把 imzML 数据转换为其他格式：

```python
from massflow.preprocess import Preprocessor

converted = Preprocessor(
    data_manager=dm,
    output_format="spectra_zarr",
    output_path="output/example.zarr",
).start()
converted.close()
```

如果需要自己写出谱图，可以把每批数据传给 `write_flat_batch(intensity_flat, lengths, coordinates, mz_axis)`：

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

- imzML 文件在调用 `close()` 后才完整。输出文件夹必须已经存在。`MSDataManagerImzML` 也可以用 `add_spectrum(mz, intensity, coordinates)` 逐条写出谱图。它不计算 `.ibd` 文件的 SHA-1 校验和，也不计算每条谱图的 *m/z* 范围、基峰和总离子流，这些值在 imzML 中写为 0。
- 写出 Zarr 时，用 `mode="w"` 创建 `MSDataManagerZarr`，并在关闭前调用 `finalize()`；没有调用 `finalize()` 的文件无法读取。不存在的文件夹会自动创建。processed 数据可以包含没有数据点的谱图；continuous 数据中每条谱图的点数必须与共享 *m/z* 轴相同。示例见 [MassFlow 元数据](./metadata.md#把元数据复制到输出)。

### 导出为 imzML

`export_imzml` 可以把谱图 Zarr 数据和离子图格式转换为 imzML，例如用于在其他软件中打开结果：

```python
from massflow.data_manager import IonImageDataManagerZarr
from massflow.tools.export_imzml import export_imzml

with IonImageDataManagerZarr(filepath="data/example_ion_image.zarr", mode="r") as source:
    imzml_path = export_imzml(source, "output/exported.imzML")
```

- 函数返回 imzML 文件的路径。不存在的文件夹会自动创建，源数据保持打开。
- 谱图类型、离子模式和扫描设置取自源数据，不包含其他元数据。与 MassFlow 写出的其他 imzML 一样，校验和与谱图统计值为 0。
- `batch_size`（默认 `256`）是每次写出的谱图数量。设置 `mask`（形状为 `(height, width)` 的数组）时，只导出其中不为 0 的像素。
- 离子图数据会先在临时文件中重新排列，该文件与输出的强度数据一样大，`temp_dir` 指定其所在文件夹。
- 源数据也可以是 imzML 文件，但不能覆盖它。

## 离子图管理器

上面的类都按谱图组织数据。对齐后的数据也可以按离子保存，这样读取某个 *m/z* 的图像会很快。`IonImageDataManagerBinary`、`IonImageDataManagerH5` 和 `IonImageDataManagerZarr` 用 `get_ion_image()`、`get_ion_vector()` 和 `get_ion_block()` 读取这些格式，详见 [离子图读取与绘制](./ion_image_visualization.md)。
