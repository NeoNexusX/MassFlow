# UMAP Dimensionality Reduction and Visualization

This page introduces the role of UMAP in MassFlow and how to interpret its results. UMAP is used for dimensionality reduction and visualization of high-dimensional mass-spectrometry features.



Authors: Leqiang Dong, Jingwei Dong

**Feedback:** If you find any problems while using MassFlow or reading the documentation, you can submit feedback through [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues), or contact us by email at 707244007@qq.com.

## Overview

In an MSI dataset, each pixel contains a large number of *m/z* positions and corresponding intensities. Directly comparing these high-dimensional mass-spectrometry features is difficult.

UMAP compresses the high-dimensional spectral features of each pixel into a smaller number of feature dimensions, while trying to keep pixels with similar overall spectral characteristics close to one another in the low-dimensional space. MassFlow maps the first three UMAP features to the RGB color channels and places them back at the pixels' spatial coordinates to form a spatial UMAP image.

The UMAP image shows whether the overall mass-spectrometry characteristics of different pixels are similar and how those differences are distributed in tissue space.

UMAP itself does not assign biological names to regions, and a particular color cannot directly be interpreted as tumor, necrotic, or normal tissue.

## Current API

The current workflow calculates UMAP and KMeans together through `SegmentationPipeline.run_umap_kmeans()`. Although the API returns both results at the same time, they serve different purposes:

- UMAP: dimensionality reduction and visualization of continuous features;
- KMeans: discrete class assignment based on the low-dimensional features.

### SegmentationPipeline.run_umap_kmeans

UMAP needs spectra with a shared *m/z* axis: peak-aligned or continuous data in an `MSDataManagerImzML` or `MSDataManagerZarr`. To store preprocessed data in a suitable form, use `Preprocessor(dm, output_format="spectra_zarr")` or the imzML output. Ion-image data are not accepted.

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

- Function: runs UMAP and KMeans using the mass-spectrometry features of each pixel and generates spatial clustering results.
- Parameters:

  - `sample_ratio`: proportion of pixels used to fit the UMAP model, in the range `(0, 1]`, default `1.0`.
    - With `1.0`, UMAP is fitted to all pixels.
    - With smaller values, UMAP is fitted to a random selection of pixels, and the other pixels are then placed with the fitted model. This reduces the memory needed for fitting very large datasets, but the result depends on the selection.

  - `transform_batch_size`: number of pixels that are placed at once after such a partial fit, default `1024`. `None` also means `1024`. It has no effect with `sample_ratio=1.0`.

  - `n_components`: number of features UMAP calculates for each pixel, default `3`. KMeans uses all of them, and the spatial image shows the first three as red, green, and blue. With one feature, the image is gray; with two, only red and green are used.

  - `umap_metric`: method for calculating distances between pixel-level mass-spectrometry features, default `"cosine"`. Keep the default for your first use.
    - `"cosine"`: Focuses more on the relative directions of two spectral features rather than their overall amplitude. This is typically the preferred choice for MSI data that has already undergone intensity normalization and where the goal is to highlight spectral pattern differences;

    - `"euclidean"`: Calculates distance based on the absolute numerical differences between features. This can be used for comparison when the differences in feature amplitude themselves are intended to contribute to region differentiation;

  - `n_neighbors`: number of neighbors considered for each pixel, default `15`. Smaller values emphasize local structure, larger values the overall structure.

  - `min_dist`, `spread`: control how closely similar pixels are placed. `min_dist` (default `0.1`) is the smallest distance between them, and `spread` (default `1.0`) sets the scale. `min_dist` must lie between `0` and `spread`.

  - `random_state`: random seed for UMAP and KMeans, default `None`. With a fixed value, repeated runs give the same result as long as the [concurrency budget](./concurrency.md) is the same; another number of threads can change the result. A fixed value does not slow down the calculation, except with `umap_compatibility_layout=True`, where UMAP then uses a single thread.

  - `umap_verbose`: with `True`, the settings, package versions, and thread limits are written to the log, and the progress of the fit is shown. Default: `False`.

The following parameters control how UMAP arranges the pixels. Their defaults are suitable in most cases:

  - `umap_init`: starting positions, default `"recursive"`. Other options are `"spectral"`, `"pca"`, `"tswspectral"`, `"random"`, and an array of shape `(number of fitted pixels, n_components)`.

  - `umap_anchor_sample_size`: maximum number of pixels used for the principal component analysis of the `"recursive"` starting positions, default `4096`. UMAP itself uses `16384`.

  - `umap_compatibility_layout`: with `True`, the neighbor search and the optimizer of UMAP versions before 0.6 are used. Default: `False`.

  - `n_epochs`: number of optimization steps. With `None` (default), UMAP chooses it according to the number of pixels.

  - `learning_rate`: initial learning rate, default `1.0`.

  - `repulsion_strength`, `negative_sample_rate`: weight and number of the pixels that push each other apart during optimization, defaults `1.0` and `5`. Higher sample rates take longer.

The KMeans parameters are described in [KMeans Tissue Region Segmentation](./segmentation.md). To run only UMAP, use [plot_umap_image](#plot-umap-image).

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

The run produces both UMAP and KMeans results. When reviewing UMAP, focus on `umap_image.png`.

The following UMAP images were obtained with three different `sample_ratio` values. They were created with an earlier version of UMAP, so the current version shows other colors:

`sample_ratio=0.1`:

![Snipaste_2026-08-090391211](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste_2026-08-090391211.jpg_view)

`sample_ratio=0.5`:

![image-20260815174917455](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260815174917515.jpg_view)

`sample_ratio=1.0`:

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

- Function: runs only UMAP, without KMeans, saves the spatial UMAP image, and returns it as an array of shape `(height, width, 4)` with red, green, blue, and opacity. Positions without data are transparent; in JPEG files, they are white.

- Parameters:

  - `output_path`: path of the image file, default `"./umap_image.jpg"`.

  - `dpi`: resolution of the saved image, default `600`.

  - `save_matrix`: with `"zarr"`, the scaled UMAP features and the pixel coordinates are saved as well. For a spectra Zarr, they are added to the source dataset as the group `analysis/umap`; for imzML data, they are written to a `.zarr` directory with the same name as the image. With `None` (default), only the image is saved.

  - `transform_batch_size`: same as in `run_umap_kmeans()`, but the default is `4096`.

  - All other parameters have the same meaning as in `run_umap_kmeans()`.

Example:

```python
from massflow.segmentation import plot_umap_image

umap_image = plot_umap_image(
    dm,
    output_path="figures/umap_image.png",
    random_state=0,
)
```

## Changes With UMAP 0.6

MassFlow now requires umap-learn 0.6.0 or later. The new version starts from other positions and uses another optimizer (Adam instead of stochastic gradient descent). The colors of the UMAP image and the numbers and borders of the KMeans classes can therefore differ from earlier results of the same data.

The following images show the same datasets with UMAP 0.5.12 (`spectral` start and stochastic gradient descent) and with the current defaults, without any adjustment of the colors:

![9bd2e871dda061ac9874f8f7f4b66c41](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/9bd2e871dda061ac9874f8f7f4b66c41.png)

![3799838df8aeae7cc16da44fee9c2749](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/3799838df8aeae7cc16da44fee9c2749.png)

The colors differ because the axes of the UMAP features have another direction. The tissue layers, fine structures, and region borders are preserved. To calculate the layout as before, set `umap_compatibility_layout=True` and `umap_init="spectral"`.

## How to Read a UMAP Image

- Pixels with similar colors in space have similar UMAP features.
- Locations where the color changes abruptly may correspond to spatial boundaries where the mass-spectrometry composition changes more clearly.
- Continuous colors represent continuous differences; they do not mean that tissue classes have already been segmented.
- When `n_components` is greater than 3, the UMAP image colors reflect only the first three dimensions while KMeans divides pixels using all dimensions, so pixels with similar colors may still fall into different clusters.
- The same color has no fixed biological meaning across different datasets or parameter settings.

UMAP results should be interpreted together with TIC images, known ion images, H&E images, or other experimental information.

## Output

When image saving is enabled by default, the result directory contains:

```text
segmentation_output/umap_kmeans/
├── umap_image.png
└── kmeans_image.png
```

`umap_image.png` is the result discussed on this page.

## References

- [`segmentation/segmentation_pipeline.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/segmentation_pipeline.py): `SegmentationPipeline` and `UmapKmeansResult`
- [`segmentation/umap_kmeans.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/umap_kmeans.py): UMAP/KMeans analysis, `plot_umap_image`, and spatial-image output
