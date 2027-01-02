# UMAP 降维与可视化

本文介绍 MassFlow 中 UMAP 的作用和结果解释。UMAP 是用于高维质谱特征降维和可视化的方法。



作者：董乐强，董京伟

**问题反馈：** 如果在使用 MassFlow 或阅读文档时发现问题，可通过 [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues) 提交反馈，或联系邮箱：707244007@qq.com。

## 概述

一张 MSI 数据中，每个像素都包含大量 *m/z* 位置及对应强度。直接比较这些高维质谱特征比较困难。

UMAP 会把每个像素的高维质谱特征压缩到较少的特征维度，使质谱整体特征相近的像素在低维空间中也尽量保持接近。MassFlow 将 UMAP 特征的前三维映射到 RGB 颜色，并重新放回像素的空间坐标中，从而形成 UMAP 空间图。

UMAP 图展示的是不同像素的整体质谱特征是否相似，以及这种差异在组织空间中怎样分布。

它本身不会给区域命名，也不能直接说明某种颜色就是肿瘤、坏死或正常组织。

## 当前 API

当前流程通过 `SegmentationPipeline.run_umap_kmeans()` 一次性计算 UMAP 和 KMeans。虽然 API 同时返回两种结果，但二者作用不同：

- UMAP：降维和连续特征可视化；
- KMeans：基于低维特征进行离散类别划分。

### SegmentationPipeline.run_umap_kmeans

UMAP 需要具有共享 *m/z* 轴的谱图，即 `MSDataManagerImzML` 或 `MSDataManagerZarr` 中峰对齐后的数据或连续型数据。预处理时使用 `Preprocessor(dm, output_format="spectra_zarr")` 或 imzML 输出，即可得到合适的数据。不接受离子图数据。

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
- 参数：

  - `sample_ratio`：用于拟合 UMAP 模型的像素比例，范围 `(0, 1]`，默认 `1.0`。
    - 为 `1.0` 时，使用全部像素拟合；
    - 取更小的值时，随机选取一部分像素拟合，再用拟合好的模型放置其余像素。这样可以减少超大数据拟合时的内存占用，但结果会受选取的像素影响；
  - `transform_batch_size`：部分拟合之后，每批放置的像素数量，默认 `1024`，`None` 同样表示 `1024`。`sample_ratio=1.0` 时不起作用；
  - `n_components`：UMAP 为每个像素计算的特征数量，默认 `3`。KMeans 使用全部特征，空间图把前三个特征显示为红、绿、蓝。只有一个特征时图像为灰度图，两个特征时只使用红色和绿色；
  - `umap_metric`：像素间质谱特征距离的计算方式，默认 `"cosine"`。第一次使用建议保持默认；
    - `"cosine"`：更关注两个像素质谱特征的相对组成方向，而不是整体幅度大小。对于已经做过强度归一化、希望突出谱型差异的 MSI 数据，通常可以优先使用；
    - `"euclidean"`：根据各特征之间的绝对数值差计算距离。当特征幅度差异本身也希望参与区域区分时可以比较使用；
  - `n_neighbors`：每个像素考虑的近邻数量，默认 `15`。较小的值更关注局部结构，较大的值更关注整体结构；
  - `min_dist`、`spread`：控制相似像素排列的紧密程度。`min_dist`（默认 `0.1`）是它们之间的最小距离，`spread`（默认 `1.0`）决定整体尺度。`min_dist` 必须在 `0` 到 `spread` 之间；
  - `random_state`：UMAP 和 KMeans 的随机种子，默认 `None`。固定后，只要[并发预算](./concurrency.md)不变，重复运行就得到相同结果；线程数不同时，结果可能不同。计算速度不受影响；只有同时设置 `umap_compatibility_layout=True` 时，UMAP 才会改用单线程；
  - `umap_verbose`：设为 `True` 时，在日志中记录参数、依赖版本和线程限制，并显示拟合进度，默认 `False`。

以下参数控制 UMAP 如何排列像素，一般保持默认即可：

  - `umap_init`：初始位置，默认 `"recursive"`。也可以使用 `"spectral"`、`"pca"`、`"tswspectral"`、`"random"`，或形状为 `(参与拟合的像素数, n_components)` 的数组；
  - `umap_anchor_sample_size`：计算 `"recursive"` 初始位置时，主成分分析最多使用的像素数量，默认 `4096`。UMAP 自身的默认值为 `16384`；
  - `umap_compatibility_layout`：设为 `True` 时，使用 UMAP 0.6 之前版本的近邻搜索和优化器，默认 `False`；
  - `n_epochs`：优化步数。为 `None`（默认）时，由 UMAP 根据像素数量决定；
  - `learning_rate`：初始学习率，默认 `1.0`；
  - `repulsion_strength`、`negative_sample_rate`：优化时相互推开的像素的权重和数量，默认分别为 `1.0` 和 `5`。`negative_sample_rate` 越大，耗时越长。

KMeans 参数见 [KMeans 组织区域划分](./segmentation.md)。只运行 UMAP 时，使用 [plot_umap_image](#plot-umap-image)。

```python
from massflow.data_manager import MSDataManagerImzML
from massflow.segmentation import SegmentationPipeline


dm = MSDataManagerImzML(filepath="data/example.imzML")
dm.load_head_data()

pipeline = SegmentationPipeline(
    dm,
    output_dir="segmentation_output",
)

result = pipeline.run_umap_kmeans(
    sample_ratio=1.0,
    n_neighbors=15,
    min_dist=0.1,
    n_clusters=10,
    save_images=True,
    show=False,
)

dm.close()
```

运行后会同时得到 UMAP 和 KMeans 结果。查看 UMAP 时重点关注 `umap_image.png`。

以下为设置三种不同 `sample_ratio` 所得到的 UMAP 图。这些图使用较早版本的 UMAP 生成，因此当前版本显示的颜色会有所不同：

`sample_ratio=0.1`：

![Snipaste_2026-08-090391211](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste_2026-08-090391211.jpg_view)

`sample_ratio=0.5`：

![image-20260815174917455](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260815174917515.jpg_view)

`sample_ratio=1.0`：

![image-20260815211057250](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260815211057364.jpg_view)

### plot_umap_image

```python
massflow.segmentation.plot_umap_image(
    data_manager: MSDataManagerImzML | MSDataManagerZarr,
    *,
    output_path: str | Path = "./umap_image.jpg",
    dpi: int = 600,
    save_matrix: Literal["zarr"] | None = None,
    sample_ratio: float = 1.0,
    transform_batch_size: int | None = 4096,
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
    random_state: int | None = None,
) -> np.ndarray
```

- 功能：只运行 UMAP，不做 KMeans，保存 UMAP 空间图，并以形状为 `(height, width, 4)` 的数组返回，四个通道依次为红、绿、蓝和不透明度。没有数据的位置为透明；保存为 JPEG 时显示为白色。
- 参数：

  - `output_path`：图片的保存路径，默认 `"./umap_image.jpg"`；
  - `dpi`：保存图片的分辨率，默认 `600`；
  - `save_matrix`：设为 `"zarr"` 时，同时保存缩放后的 UMAP 特征和像素坐标。谱图 Zarr 数据会写入源数据集的 `analysis/umap` 组，imzML 数据写入与图片同名的 `.zarr` 目录。为 `None`（默认）时只保存图片；
  - `transform_batch_size`：含义与 `run_umap_kmeans()` 相同，但默认为 `4096`；
  - 其他参数的含义与 `run_umap_kmeans()` 相同。

示例：

```python
from massflow.segmentation import plot_umap_image

umap_image = plot_umap_image(
    dm,
    output_path="figures/umap_image.png",
    random_state=0,
)
```

## UMAP 0.6 带来的变化

MassFlow 现在需要 umap-learn 0.6.0 或更高版本。新版本使用不同的初始位置和优化器（Adam 代替随机梯度下降），因此同一份数据的 UMAP 图颜色、KMeans 类别编号和边界可能与早期结果不同。

以下图片对比了同样的数据在 UMAP 0.5.12（`spectral` 初始位置和随机梯度下降）与当前默认设置下的结果，颜色未做任何调整：

![9bd2e871dda061ac9874f8f7f4b66c41](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/9bd2e871dda061ac9874f8f7f4b66c41.png)

![3799838df8aeae7cc16da44fee9c2749](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/3799838df8aeae7cc16da44fee9c2749.png)

颜色不同，是因为 UMAP 特征的坐标轴方向发生了变化；组织内部的空间层次、细微结构和区域边界保持一致。如果希望按原来的方式计算布局，请设置 `umap_compatibility_layout=True` 和 `umap_init="spectral"`。

## UMAP 图怎样看

- 空间上颜色接近的像素，表示它们的 UMAP 特征较接近；
- 颜色突然变化的位置可能对应质谱组成发生较明显变化的空间边界；
- 连续颜色表示连续差异，并不是已经完成了组织类别划分；
- 当 `n_components` 大于 3 时，UMAP 图的颜色只反映前三维，而 KMeans 划分基于全部维度，因此颜色相近的像素也可能被分到不同类别；
- 不同数据集或不同参数下，相同颜色没有固定生物学含义。

UMAP 结果应结合 TIC、已知离子图、H&E 或其他实验信息解释。

## 输出结果

默认保存图像时，结果目录中会包含：

```text
segmentation_output/umap_kmeans/
├── umap_image.png
└── kmeans_image.png
```

其中 `umap_image.png` 是本页关注的结果。 

## 参考

- [`segmentation/segmentation_pipeline.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/segmentation_pipeline.py)：`SegmentationPipeline` 和 `UmapKmeansResult`
- [`segmentation/umap_kmeans.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/umap_kmeans.py)：UMAP/KMeans 分析、`plot_umap_image` 和空间图输出
