# KMeans 组织区域划分

本文介绍 MassFlow 中的 KMeans 组织区域划分、结果检查以及区域删除或保留流程。



作者：董乐强，董京伟

**问题反馈：** 如果在使用 MassFlow 或阅读文档时发现问题，可通过 [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues) 提交反馈，或联系邮箱：707244007@qq.com。

## 概述

MSI 组织中的不同区域可能具有不同的整体质谱特征。KMeans 会根据低维特征把像素分成指定数量的离散类别，并将分类结果重新映射到原始组织空间中，从而直观显示不同类别在组织中的分布位置。

组织区域划分后，可以得到以下结果：

1. KMeans 为每个像素分配一个类别编号；
2. 属于同一类别的像素会以相同颜色显示在组织空间中，从而形成一个或多个区域；
3. 使用者结合 TIC、离子图、H&E 和组织位置判断哪些类别是背景、组织主体或其他感兴趣区域；
4. 根据判断结果选择需要删除或保留的类别，并生成区域处理预览；
5. 确认预览结果符合预期后，再将对应的区域掩码应用到 MSI 数据中。

## 推荐使用方法

MassFlow 的组织区域划分通常需要经过“运行 → 查看结果 → 判断区域 → 生成预览 → 人工确认”的过程，因此推荐在 Jupyter Notebook 中按照本文顺序逐步运行代码。

如果还不熟悉 Jupyter Notebook，可以先阅读[最佳实践](./jupyter.md)。

## 功能说明

### SegmentationPipeline.run_umap_kmeans

```python
massflow.segmentation.SegmentationPipeline.run_umap_kmeans(
    *,
    sample_ratio: float = 1.0,
    transform_batch_size: int | None = 1024,
    dpi: int = 600,
    save_images: bool = True,
    save_matrix: Literal["npz", "zarr"] | None = None,
    n_components: int = 3,
    umap_metric: str = "cosine",
    n_neighbors: int = 15,
    min_dist: float = 0.1,
    spread: float = 1.0,
    n_epochs: int | None = None,
    learning_rate: float = 1.0,
    umap_init: str | np.ndarray = "recursive",
    umap_compatibility_layout: bool = False,
    umap_anchor_sample_size: int = 4096,
    umap_verbose: bool = False,
    repulsion_strength: float = 1.0,
    negative_sample_rate: int = 5,
    n_clusters: int = 10,
    kmeans_init: KMeansInit = "k-means++",
    n_init: int | Literal["auto"] = "auto",
    max_iter: int = 300,
    tol: float = 1e-4,
    algorithm: Literal["lloyd", "elkan"] = "lloyd",
    random_state: int | None = None,
    show: bool = False,
) -> UmapKmeansResult
```

- 功能：根据每个像素的质谱特征运行 UMAP 和 KMeans，并生成空间聚类结果。
- 参数：本页主要关注 KMeans 相关参数：
  - `n_clusters`：类别数量，默认 `10`，当前支持 `1–20`。数值越大，区域划分越细，但同一组织区域也更可能被拆成多个小类；
  - `n_init`：使用不同初始中心运行 KMeans 的次数，保留其中最好的结果。为 `"auto"`（默认）时，`kmeans_init="k-means++"` 和给定中心运行一次，`"random"` 和函数运行十次；
  - `kmeans_init`：初始中心的选取方式，默认 `"k-means++"`。也可以使用 `"random"`、形状为 `(n_clusters, n_components)` 的数组，或一个函数：它接收特征矩阵、类别数量和随机数生成器，并返回初始中心；
  - `max_iter`、`tol`：运行达到 `max_iter` 次迭代（默认 `300`），或中心的变化小于相对容差 `tol`（默认 `1e-4`）时停止；
  - `algorithm`：`"lloyd"`（默认）或 `"elkan"`。类别分得很开时 `"elkan"` 可能更快，但占用更多内存；
  - `random_state`：UMAP 和 KMeans 的随机种子，默认 `None`。固定后，只要[并发预算](./concurrency.md)不变，重复运行就得到相同结果；
  - `save_images`：是否保存 UMAP 和 KMeans 图像（`umap_image.png` 和 `kmeans_image.png`），默认 `True`。
  - `save_matrix`：是否保存可再次加载的聚类结果。`"npz"` 写出 `umap_kmeans_result.npz`，`"zarr"` 写出 `umap_kmeans_result.zarr`，两者都会同时写出 `kmeans_label_colors.json`；为 `None`（默认）时不保存。
  - `dpi`：保存图片的分辨率，默认 `600`。
  - `show`：是否在运行时显示 KMeans 图，默认 `False`。只有在 `save_images=True` 时生效。
  - UMAP 相关参数见 [UMAP 降维与可视化](./umap.md)。
- 输出：返回 `UmapKmeansResult`，其中包含 UMAP 空间图、KMeans 空间图、每个像素的聚类编号以及编号对应的显示颜色。文件写入 `output_dir` 下的 `umap_kmeans` 目录。强度全为 0 的像素不参与聚类，编号为 `-1`，后面的区域选择方法也不会保留这些像素。
- 再次运行该方法会清除当前的区域掩码。



以下示例按 Jupyter Notebook 单元格顺序运行。前面单元格中创建的 `dm`、`pipeline` 会在后续示例中继续使用。

第一个单元格先读取数据并创建 `SegmentationPipeline`：

```python
from massflow.data_manager import MSDataManagerImzML
from massflow.segmentation import SegmentationPipeline


dm = MSDataManagerImzML(filepath="data/example.imzML")
dm.load_head_data()

pipeline = SegmentationPipeline(
    dm,
    output_dir="segmentation_output",
)
```

这一步完成后，当前 Notebook 中会有两个变量：`dm` 和 `pipeline`。

后面的代码会继续使用这两个变量，不需要再次读取数据。



继续使用上一步创建的 `pipeline`：

```python
result = pipeline.run_umap_kmeans(
    sample_ratio=1.0,
    n_clusters=10,
    n_init="auto",
    random_state=0,
    save_images=True,
    save_matrix="zarr",
    show=False,
)
```

该步骤会先获取每个像素的低维特征，再使用 KMeans 将像素划分为不同类别，并把聚类结果重新映射到组织空间。

KMeans 使用全部 UMAP 特征进行划分。如果默认的三个特征没有把重要区域分开，可以尝试更大的值，例如 `n_components=10`；UMAP 图仍然显示前三个特征。



如果希望查看类别编号和图中颜色之间的对应关系，可以继续运行：

```python
result.print_label_colors()
```

用 `save_matrix` 保存的结果之后可以直接加载，不需要重新运行 UMAP 和 KMeans；以 `"npz"` 保存的结果使用 `UmapKmeansResult.from_npz()` 加载。早期版本保存的结果同样可以加载：

```python
from massflow.segmentation import SegmentationPipeline, UmapKmeansResult

result = UmapKmeansResult.from_zarr(
    "segmentation_output/umap_kmeans/umap_kmeans_result.zarr"
)
pipeline = SegmentationPipeline(
    dm,
    output_dir="segmentation_output",
    result=result,
)
```



输出结果展示：

参考数据集 1：

原始 TIC 图：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_202608082131214321.jpg_view" alt="img_202608082131214321" style="zoom: 17%;" />

KMeans 聚类结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_2026080912312314.jpg_view" alt="img_2026080912312314" style="zoom:20%;" />

对应的 UMAP 图：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste_2026-08-090391211.jpg_view" alt="Snipaste_2026-08-090391211" style="zoom:40%;" />

参考数据集 2：

原始 TIC 图：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215507513.jpg_view" alt="tic_image_5" style="zoom: 20%;" />

KMeans 聚类结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215611912.jpg_view" alt="kmeans_image" style="zoom:20%;" />



对应的 UMAP 图：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215755329.jpg_view" alt="image-20260821215755050" style="zoom:37%;" />



### SegmentationPipeline.remove_clusters

```python
pipeline.remove_clusters(labels_to_remove)
```

- 功能：删除使用者已经确认不需要的聚类类别，并生成透明区域预览图。
- 参数：
  - `labels_to_remove`：需要删除的 KMeans 类别编号。至少需要提供一个非负类别编号。
- 输出：返回二维区域掩码，并在 `cluster_segmentation` 目录中生成透明 UMAP 和 KMeans 预览图。
- 该步骤只建立区域掩码，不会直接修改原始 MSI 数据。`remove_clusters()`、`remove_background()` 和 `keep_clusters()` 每次调用都会替换之前的掩码。



示例：

如果想要删除指定的聚类区域，可以运行：

```python
# 使用上文已经创建并运行过 SegmentationPipeline 的 pipeline 变量
labels_to_remove=[0]

pipeline.remove_clusters(labels_to_remove)
```

运行后会生成待移除区域的预览图。

实验数据 1：

KMeans 预览图结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste%20remove_2026-08-09_221537.jpg_view" alt="Snipaste remove_2026-08-09_221537" style="zoom:26%;" />

原始结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_2026080912312314.jpg_view" alt="img_2026080912312314" style="zoom:20%;" />

实验数据 2：

KMeans 预览图结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821220143396.jpg_view" alt="image-20260821220143276" style="zoom:35%;" />

原始结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215611912.jpg_view" alt="kmeans_image" style="zoom:20%;" />

### SegmentationPipeline.remove_background

```python
pipeline.remove_background(
    labels_to_remove=None,
    *,
    remove_num=1,
)
```

- 功能：从图像外侧开始，自动寻找并删除位于外层的聚类区域。
- 参数：
  - `labels_to_remove`：可选，用于限制允许被自动删除的类别；不填写时会从所有类别中寻找外层区域。
  - `remove_num`：连续删除多少层外侧区域，默认 `1`，输入必须为正整数。
- 每一层都会选出在剩余区域外边缘上像素最多的类别，并且只删除该类别中与外边缘相连的部分；组织内部属于同一类别的区域会保留。
- 输出：返回二维区域掩码，并在 `cluster_segmentation` 目录中生成透明区域预览图。
- 该方法适合背景主要位于组织外围的情况。如果真实组织本身接触图像边缘，自动判断可能误删真实组织，因此必须检查预览结果。



示例：

如果已经确认图像外围的聚类区域属于背景，可以继续运行：

```python
# 使用上文已经创建并运行过 SegmentationPipeline 的 pipeline 变量
pipeline.remove_background(
    labels_to_remove=None,
    remove_num=1,
)
```

该操作会根据聚类结果识别与图像外围相连的区域，并生成待移除区域预览。

实验数据 1：

KMeans 预览图结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste%20background_2026-08-09_22-24-41.jpg_view" alt="Snipaste background_2026-08-09_22-24-41" style="zoom: 36%;" />

原始结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_2026080912312314.jpg_view" alt="img_2026080912312314" style="zoom:20%;" />

实验数据 2：

KMeans 预览图结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821220257399.jpg_view" alt="image-20260821220257315" style="zoom: 47%;" />

原始结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215611912.jpg_view" alt="kmeans_image" style="zoom:20%;" />

### SegmentationPipeline.keep_clusters

```python
pipeline.keep_clusters(labels_to_keep)
```

- 功能：保留指定类别以及被这些类别在空间上包围的内部区域。
- 参数：
  - `labels_to_keep`：需要保留的 KMeans 类别编号。至少需要提供一个非负类别编号。
- 输出：返回二维区域掩码，并在 `cluster_segmentation` 目录中生成透明区域预览图。

- 需要注意，`keep_clusters()` 并不等同于简单地“只保留这些标签”。当前实现还会保留被指定区域包围的内部区域，因此应先检查预览结果。

示例：

如果已经确定只希望保留某些感兴趣的区域，可运行以下示例：

```python
# 使用上文已经创建并运行过 SegmentationPipeline 的 pipeline 变量
labels_to_keep=[4]
pipeline.keep_clusters(labels_to_keep)
```

该操作会将指定的聚类类别设为保留区域，同时保留被该区域包围的内部区域，并生成预览图。

实验数据 1：

KMeans 预览图结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste%20keep_2026-08-09_22-30-40.jpg_view" alt="Snipaste keep_2026-08-09_22-30-40" style="zoom: 42%;" />

原始结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_2026080912312314.jpg_view" alt="img_2026080912312314" style="zoom:20%;" />

实验数据 2：

KMeans 预览图结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215942056.jpg_view" alt="image-20260821215941976" style="zoom:50%;" />

原始结果：

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215611912.jpg_view" alt="kmeans_image" style="zoom:20%;" />

### SegmentationPipeline.apply_region_mask

```python
pipeline.apply_region_mask(
    output_path,
    *,
    batch_size=256,
    temp_dir=None,
)
```

- 功能：将已经确认的区域掩码应用到原始数据，并生成新的 MSI 数据。
- 参数：
  - `output_path`：新数据的保存路径。
  - `batch_size`：每批处理的谱图数（imzML 和谱图 Zarr）或离子图数（Binary/H5/Zarr），默认 `256`，必须为正数。
  - `temp_dir`：临时文件目录，仅在把离子图数据写成 imzML 时需要，可不填写。
- 输出：返回新数据的数据管理器。`output_path` 以 `.imzML` 结尾时，无论输入是什么格式，都写出 imzML；否则与输入格式相同。
- 支持的数据：imzML、谱图 Zarr 和离子图 Binary/H5/Zarr。
- 不能覆盖源数据：`output_path` 指向源数据时抛出 `ValueError`。

示例：

真正将区域处理结果应用到 MSI 数据，需要使用：

```python
# 使用上文运行过 remove_clusters()、remove_background() 或 keep_clusters() 的 pipeline 变量

masked = pipeline.apply_region_mask(
    output_path="data/tissue_only.imzML",
    temp_dir="temp/segmentation",
)
```

这一步会根据已经确认的区域掩码生成新的 MSI 数据。

掩码也可以应用到同一份数据的离子图文件。UMAP 和 KMeans 需要谱图，因此先在谱图数据上运行，再把结果传给另一个 pipeline：

```python
from massflow.data_manager import IonImageDataManagerZarr
from massflow.segmentation import SegmentationPipeline

ion_dm = IonImageDataManagerZarr(filepath="data/example_ion_image.zarr", mode="r")
ion_pipeline = SegmentationPipeline(ion_dm, result=result)
ion_pipeline.remove_clusters([0])
masked_images = ion_pipeline.apply_region_mask("data/tissue_only.zarr")
```



## 总体工作流程图

```mermaid
graph TD
  A["共享 m/z 轴的 MSI 数据"] --> B["生成 TIC 图"]
  B --> C["运行 UMAP/KMeans"]
  C --> D["查看聚类编号和空间位置"]
  D --> E["结合 H&E 和离子图解释"]
  E --> F["生成删除范围预览"]
  F --> G{"预览结果是否合理？"}
  G -->|"是"| H["应用掩码并生成新数据"]
  G -->|"否"| I["修改标签或重新聚类"]
```

## 聚类与区域选择方法说明

### KMeans

KMeans 根据 UMAP 得到的特征，将像素分成指定数量的类别。

例如：

```python
n_clusters=10
```

表示尝试把当前像素划分为 10 类。

- `n_clusters` 较小：区域划分更粗；
- `n_clusters` 较大：区域划分更细，但同一种组织可能被拆成多个小类别。

当前实现最多支持 20 个类别。

### 三种区域选择方式

| 方法                | 作用                               |
| ------------------- | ---------------------------------- |
| `remove_clusters`   | 删除明确指定的类别                 |
| `remove_background` | 自动从图像外侧逐层删除类别         |
| `keep_clusters`     | 保留指定类别以及被其包围的内部区域 |

对于第一次处理新数据，建议优先使用 `remove_clusters()`，因为需要删除哪些类别由使用者明确指定，更容易检查和复核。



## 错误处理

- imzML 或谱图 Zarr 数据没有共享 *m/z* 轴时会抛出 `ValueError`。
- 在执行 `remove_clusters()`、`remove_background()` 或 `keep_clusters()` 之前，必须先运行 `run_umap_kmeans()` 或加载已有的 `UmapKmeansResult`，否则抛出 `RuntimeError`。
- 在执行 `apply_region_mask()` 之前，必须先生成区域掩码，否则抛出 `RuntimeError`。
- `apply_region_mask()` 的掩码形状必须与数据的空间尺寸一致；如果掩码没有保留任何像素，会抛出 `ValueError`。
- UMAP/KMeans 支持 imzML 和谱图 Zarr（`MSDataManagerZarr`）；传入离子图数据时抛出 `TypeError`。`apply_region_mask()` 支持以上全部格式。

## 参考

- [`segmentation/segmentation_pipeline.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/segmentation_pipeline.py)：`SegmentationPipeline` 和 `UmapKmeansResult`
- [`segmentation/umap_kmeans.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/umap_kmeans.py)：UMAP/KMeans 分析和空间图输出
- [`segmentation/cluster_segmentation.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/cluster_segmentation.py)：聚类区域删除、外围背景删除和目标区域保留
- [`segmentation/region_mask.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/region_mask.py)：空间掩码应用和数据写出
