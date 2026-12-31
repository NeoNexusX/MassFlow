# MassFlow 命名规范

本文说明 MassFlow 源码中使用的命名方式。扩展 MassFlow 或编写示例时，请遵循这些约定。

## 总则

- 名称应当说明含义，避免使用质谱领域中不常见的缩写。例如使用 `source_dm`、`aligned_dm`，不要使用 `tmp1`、`val2`。
- 同一事物沿用已有的名称，不要为已有的参数或操作再起一个名字。
- 单个字母只用于循环序号和简短的公式。

## Python 命名

| 类别 | 形式 | 示例 |
| --- | --- | --- |
| 模块、函数、方法、参数、变量 | `snake_case` | `ms_data_manager_imzml.py`、`load_head_data`、`mz_axis` |
| 类 | `PascalCase` | `MassSpectrumSet`、`MSDataManagerImzML`、`IonImageDataManagerH5` |
| 常量 | `ALL_CAPS` | `ZARR_MODE_CONTINUOUS`、`ZARR_FORMAT_VERSION` |
| 内部名称 | 单下划线开头 | `_reader`、`_queue`、`_require_reader` |

- 类名中的缩写保持通常的写法：`MS`、`ImzML`、`H5`、`Zarr`。元数据类 `MetaDataImzMl` 是例外，请保持其现有拼写。
- 调用 Numba 编译算法的函数以 `_numba` 结尾，编译函数本身通常以 `_jit` 结尾。预处理方法的名称也以 `_numba` 结尾，例如 `"gaussian_numba"`。
- 不要使用其他模块的内部名称。公开名称从包中导入，例如 `from massflow.data_manager import MSDataManagerImzML`。

## 类名

| 用途 | 类 |
| --- | --- |
| 单条谱图 | `Spectrum`、`SpectrumImzML`、`SpectrumZarr` |
| 谱图集合 | `MassSpectrumSet` |
| 像素坐标 | `PixelCoordinates` |
| 读写谱图 | `MSDataManager`、`MSDataManagerImzML`、`MSDataManagerZarr` |
| 读写离子图 | `IonImageDataManager`、`IonImageDataManagerBinary`、`IonImageDataManagerH5`、`IonImageDataManagerZarr` |
| 元数据 | `MetaDataBase`、`MetaDataImzMl`、`MetaDataZarr` |
| 预处理 | `Preprocessor`、`FlatPreprocess` |
| 分割 | `SegmentationPipeline`、`UmapKmeansResult` |

为新的文件格式添加类时，使用“基类名 + 格式名”的形式，例如 `MSDataManagerZarr`。

## 方法名

方法名以动词开头：

| 名称 | 含义 |
| --- | --- |
| `load_head_data()` | 读取元数据，并为读取谱图做好准备 |
| `flat_generator()`、`matrix_generator()` | 分批返回谱图 |
| `write_flat_batch()`、`add_spectrum()` | 写出一批或一条谱图 |
| `get_ion_image()`、`get_ion_vector()`、`get_ion_block()` | 通过离子图管理器读取离子图 |
| `read_ion_image()`、`plot_ion_image()` | 从任意受支持的管理器读取或绘制离子图 |
| `finalize()` | 完成输出文件 |
| `close()` | 关闭文件并释放资源 |

## 参数和变量

| 名称 | 含义 |
| --- | --- |
| `dm`、`data_manager` | 数据管理器 |
| `mz`、`mz_list`、`mz_axis` | *m/z* 值；`mz_axis` 是所有谱图共享的轴 |
| `intensity`、`intensity_flat` | 强度；`_flat` 表示多条谱图的数值依次连接 |
| `lengths` | 每条谱图的数据点数量 |
| `coordinates` | 像素坐标，顺序为 `x, y, z` |
| `batch_size`、`max_threads`、`temp_dir`、`output_path` | 批次大小、线程数、临时文件夹、结果路径 |

这些参数的顺序并不处处相同。例如，`MSDataManagerImzML.add_spectrum()` 的顺序为 `mz, intensity, coordinates`，而底层的 `MSIZarrWriter.add_spectrum()` 为 `intensity, coordinates, mz`。使用前请核对函数签名，或按名称传递参数。

## 元数据字段

字段名不带前缀：`meta.pixel_size_x`、`meta.continuous`、`meta.profile_spectrum`。`print(meta)` 会在每个名称前加上 `meta_`，但这个前缀不是 Python 名称的一部分。详见 [MassFlow 元数据](./metadata.md)。

## 文件中的名称

- **Zarr**：组名为 `metadata`、`axes`、`spectra`、`ion_image` 和 `stats`；数组名为 `intensity`、`offsets`、`coordinates`、`mz`、`mask`、`mean_spectrum`、`tic` 和 `rms`。详见 [Zarr 格式规范](./zarr_schema.md)。
- **H5**：数据集名为 `mz_axis`、`coordinates` 和 `ion_images`；属性 `width`、`height`、`n_ions` 和 `n_pixels` 表示各个维度。
- **存储方式**：`continuous` 表示所有谱图共享一条 *m/z* 轴，`processed` 表示每条谱图有各自的 *m/z* 轴。
- **文件访问**：支持写入的管理器使用 `mode="r"` 或 `mode="w"`。
