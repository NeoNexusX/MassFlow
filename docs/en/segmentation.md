# KMeans Tissue Region Segmentation

This page introduces KMeans-based tissue region segmentation in MassFlow, including result inspection and the workflow for removing or retaining regions.



Authors: Leqiang Dong, Jingwei Dong

**Feedback:** If you find any problems while using MassFlow or reading the documentation, you can submit feedback through [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues), or contact us by email at 707244007@qq.com.

## Overview

Different regions in MSI tissue may have different overall mass-spectrometry characteristics. KMeans divides pixels into a specified number of discrete classes based on low-dimensional features and maps the classification results back to the original tissue space, making it easy to see where different classes are distributed in the tissue.

After tissue-region segmentation, the following results can be obtained:

1. KMeans assigns a class label to every pixel.
2. Pixels belonging to the same class are displayed with the same color in tissue space, forming one or more spatial regions
3. Users combine TIC images, ion images, H&E images, and tissue location to determine which classes correspond to background, the main tissue area, or other regions of interest.
4. Based on the analysis results, select the categories to be deleted or retained, and generate a preview of the area processing.
5. After confirming that the preview is reasonable, the corresponding region mask is applied to the MSI data.

## Recommended Usage

Tissue-region segmentation in MassFlow generally follows a “run → inspect results → identify regions → generate preview → manually confirm” process. We recommend running the code step by step in Jupyter Notebook, following the order shown on this page.

If you are not familiar with Jupyter Notebook, please read [Best Practices](./jupyter.md) first.

## Function Description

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

- Function: runs UMAP and KMeans using the mass-spectrometry features of each pixel and generates spatial clustering results.
- Parameters: this page focuses on KMeans-related parameters:
  - `n_clusters`: number of classes, default `10`. The current implementation supports `1–20`. Larger values produce finer segmentation, but the same tissue region is also more likely to be split into several smaller classes.
  - `n_init`: number of KMeans runs with different starting centers; the best result is kept. With `"auto"` (default), one run is made for `kmeans_init="k-means++"` and for given centers, and ten runs for `"random"` and for a function.
  - `kmeans_init`: how the starting centers are chosen, default `"k-means++"`. Other options are `"random"`, an array of shape `(n_clusters, n_components)`, and a function that receives the feature matrix, the number of classes, and a random number generator and returns the centers.
  - `max_iter`, `tol`: a run ends after `max_iter` iterations (default `300`) or as soon as the centers change by less than the relative tolerance `tol` (default `1e-4`).
  - `algorithm`: `"lloyd"` (default) or `"elkan"`. `"elkan"` can be faster if the classes are well separated, but uses more memory.
  - `random_state`: random seed for UMAP and KMeans, default `None`. With a fixed value, repeated runs give the same result as long as the [concurrency budget](./concurrency.md) is the same.
  - `save_images`: whether to save UMAP and KMeans images (`umap_image.png` and `kmeans_image.png`), default `True`.
  - `save_matrix`: whether to save clustering results that can be loaded again. `"npz"` writes `umap_kmeans_result.npz`, `"zarr"` writes `umap_kmeans_result.zarr`; both also write `kmeans_label_colors.json`. With `None` (default), nothing is saved.
  - `dpi`: resolution of saved images, default `600`.
  - `show`: whether to display the KMeans image while running, default `False`. It only has an effect with `save_images=True`.
  - For UMAP-related parameters, please see [UMAP Dimensionality Reduction and Visualization](./umap.md).
- Output: returns `UmapKmeansResult`, which contains the spatial UMAP image, spatial KMeans image, cluster label for each pixel, and the display color corresponding to each label. Files are written to the `umap_kmeans` directory below `output_dir`. Pixels whose spectrum contains only zeros are not clustered; their label is `-1`, and they are never retained by the region-selection methods below.
- Running this method again discards the current region mask.



The following example is intended to be run in Jupyter Notebook cell order. The `dm` and `pipeline` variables created in earlier cells are reused in later examples.

In the first cell, load the data and create a `SegmentationPipeline`:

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

After this step, two variables are created in the Notebook: `dm` and `pipeline`.

The later code continues to use these variables, so the data do not need to be loaded again.



Continue using the `pipeline` created above:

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

This step first obtains low-dimensional features for each pixel, then uses KMeans to assign the pixels to different classes and maps the clustering result back to tissue space.

The KMeans classes are based on all UMAP features. If important regions are not separated with the default of three features, try a larger value, such as `n_components=10`. The UMAP image still shows the first three.



To inspect the correspondence between class labels and colors in the image, run:

```python
result.print_label_colors()
```

A result saved with `save_matrix` can be loaded later, so that UMAP and KMeans do not need to run again. Use `UmapKmeansResult.from_npz()` for a result saved as `"npz"`. Results saved by earlier versions can be loaded as well:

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



Example output:

Reference dataset 1:

Original TIC image:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_202608082131214321.jpg_view" alt="img_202608082131214321" style="zoom: 17%;" />

KMeans clustering result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_2026080912312314.jpg_view" alt="img_2026080912312314" style="zoom:20%;" />

Corresponding UMAP image:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste_2026-08-090391211.jpg_view" alt="Snipaste_2026-08-090391211" style="zoom:40%;" />

Reference dataset 2:

Original TIC image:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215507513.jpg_view" alt="tic_image_5" style="zoom: 20%;" />

KMeans clustering result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215611912.jpg_view" alt="kmeans_image" style="zoom:20%;" />

Corresponding UMAP image:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215755329.jpg_view" alt="image-20260821215755050" style="zoom:37%;" />

### SegmentationPipeline.remove_clusters

```python
pipeline.remove_clusters(labels_to_remove)
```

- Function: removes cluster classes that the user has confirmed are not needed and generates transparent preview images of the selected regions.
- Parameters:
  - `labels_to_remove`: KMeans class labels to remove. At least one non-negative class label must be provided.
- Output: returns a two-dimensional region mask and generates transparent UMAP and KMeans preview images in the `cluster_segmentation` directory.
- This step only constructs a region mask; it does not directly modify the original MSI data. `remove_clusters()`, `remove_background()`, and `keep_clusters()` each replace the mask of an earlier call.



Example:

To remove a specified cluster region, run:

```python
# Use the pipeline variable created and run with SegmentationPipeline above
labels_to_remove=[0]

pipeline.remove_clusters(labels_to_remove)
```

A preview of the regions to be removed is generated.

Experimental dataset 1:

KMeans preview result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste%20remove_2026-08-09_221537.jpg_view" alt="Snipaste remove_2026-08-09_221537" style="zoom:26%;" />

Original result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_2026080912312314.jpg_view" alt="img_2026080912312314" style="zoom:20%;" />

Experimental dataset 2:

KMeans preview result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821220143396.jpg_view" alt="image-20260821220143276" style="zoom:35%;" />

Original result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215611912.jpg_view" alt="kmeans_image" style="zoom:20%;" />

### SegmentationPipeline.remove_background

```python
pipeline.remove_background(
    labels_to_remove=None,
    *,
    remove_num=1,
)
```

- Function: automatically searches from the outside of the image inward and removes outer cluster regions.
- Parameters:
  - `labels_to_remove`: optional. Restricts which classes are allowed to be removed automatically. If omitted, the outer region is searched across all classes.
  - `remove_num`: number of consecutive outer layers to remove, default `1`. The input must be a positive integer.
- For each layer, the class with the most pixels on the outer edge of the remaining region is selected. Only the parts of this class that touch the edge are removed; areas of the same class further inside the tissue remain.
- Output: returns a two-dimensional region mask and generates transparent region-preview images in the `cluster_segmentation` directory.
- This method is suitable when the background is mainly located around the outside of the tissue. If real tissue itself touches the image boundary, automatic identification may remove real tissue by mistake, so the preview must be checked.



Example:

If you have confirmed that the cluster regions around the outside of the image are background, continue with:

```python
# Use the pipeline variable created and run with SegmentationPipeline above
pipeline.remove_background(
    labels_to_remove=None,
    remove_num=1,
)
```

This operation identifies regions connected to the outside of the image according to the clustering result and generates a preview of the regions to be removed.

Experimental dataset 1:

KMeans preview result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste%20background_2026-08-09_22-24-41.jpg_view" alt="Snipaste background_2026-08-09_22-24-41" style="zoom: 36%;" />

Original result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_2026080912312314.jpg_view" alt="img_2026080912312314" style="zoom:20%;" />

Experimental dataset 2:

KMeans preview result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821220257399.jpg_view" alt="image-20260821220257315" style="zoom: 47%;" />

Original result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215611912.jpg_view" alt="kmeans_image" style="zoom:20%;" />

### SegmentationPipeline.keep_clusters

```python
pipeline.keep_clusters(labels_to_keep)
```

- Function: retains specified classes as well as internal regions spatially enclosed by those classes.
- Parameters:
  - `labels_to_keep`: KMeans class labels to retain. At least one non-negative class label must be provided.
- Output: returns a two-dimensional region mask and generates transparent region-preview images in the `cluster_segmentation` directory.

- Note that `keep_clusters()` is not equivalent to simply “keep only these labels.” Current implementation also retains internal regions enclosed by the specified regions, so the preview should be checked first.

Example:

If you have already determined that only certain regions of interest should be retained, run:

```python
# Use the pipeline variable created and run with SegmentationPipeline above
labels_to_keep=[4]
pipeline.keep_clusters(labels_to_keep)
```

This operation sets the specified cluster classes as retained regions, also retains internal regions enclosed by them, and generates a preview image.

Experimental dataset 1:

KMeans preview result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste%20keep_2026-08-09_22-30-40.jpg_view" alt="Snipaste keep_2026-08-09_22-30-40" style="zoom: 42%;" />

Original result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/img_2026080912312314.jpg_view" alt="img_2026080912312314" style="zoom:20%;" />

Experimental dataset 2:

KMeans preview result:

<img src="https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260821215942056.jpg_view" alt="image-20260821215941976" style="zoom:50%;" />

Original result:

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

- Function: applies the confirmed region mask to the original data and generates a new MSI dataset.
- Parameters:
  - `output_path`: path for saving the new dataset.
  - `batch_size`: number of spectra (imzML and spectra Zarr) or ion images (Binary/H5/Zarr) processed in each batch, default `256`. It must be positive.
  - `temp_dir`: directory for temporary files, which are only needed when ion-image data are written as imzML; it can be omitted.
- Output: returns a data manager with the new dataset. If `output_path` ends with `.imzML`, the output is imzML, whatever the format of the input. Otherwise, it has the format of the input.
- Supported data: imzML, spectra Zarr, and ion-image Binary/H5/Zarr.
- The source dataset cannot be overwritten; a `ValueError` is raised if `output_path` refers to it.

Example:

To actually apply the region-processing result to the MSI data, use:

```python
# Use the pipeline variable modified by remove_clusters(), remove_background(), or keep_clusters() above

masked = pipeline.apply_region_mask(
    output_path="data/tissue_only.imzML",
    temp_dir="temp/segmentation",
)
```

This step generates a new MSI dataset according to the confirmed region mask.

The mask can also be applied to an ion-image file of the same data. UMAP and KMeans need spectra, so run them on the spectra first, and then pass the result to a second pipeline:

```python
from massflow.data_manager import IonImageDataManagerZarr
from massflow.segmentation import SegmentationPipeline

ion_dm = IonImageDataManagerZarr(filepath="data/example_ion_image.zarr", mode="r")
ion_pipeline = SegmentationPipeline(ion_dm, result=result)
ion_pipeline.remove_clusters([0])
masked_images = ion_pipeline.apply_region_mask("data/tissue_only.zarr")
```



## Overall Workflow

```mermaid
graph TD
  A["MSI data with a shared m/z axis"] --> B["Generate TIC image"]
  B --> C["Run UMAP/KMeans"]
  C --> D["Inspect cluster labels and spatial locations"]
  D --> E["Interpret together with H&E and ion images"]
  E --> F["Generate preview of regions to remove"]
  F --> G{"Is the preview reasonable?"}
  G -->|"Yes"| H["Apply mask and generate new data"]
  G -->|"No"| I["Change labels or rerun clustering"]
```

## Clustering and Region-Selection Methods

### KMeans

KMeans uses features obtained from UMAP to divide pixels into a specified number of classes.

For example:

```python
n_clusters=10
```

means that the current pixels are divided into 10 classes.

- Smaller `n_clusters`: coarser region segmentation.
- Larger `n_clusters`: finer region segmentation, but the same type of tissue may be split into several smaller classes.

The current implementation supports up to 20 classes.

### Three Region-Selection Methods

| Method | Purpose |
| ------------------- | ---------------------------------- |
| `remove_clusters` | Remove explicitly specified classes |
| `remove_background` | Automatically remove classes layer by layer from the outside of the image |
| `keep_clusters` | Retain specified classes and internal regions enclosed by them |

When processing a new dataset for the first time, `remove_clusters()` is recommended as the first choice because the user explicitly specifies which classes should be removed, making the result easier to check and review.



## Error Handling

- A `ValueError` is raised when imzML or spectra Zarr data have no shared *m/z* axis.
- Before running `remove_clusters()`, `remove_background()`, or `keep_clusters()`, you must first run `run_umap_kmeans()` or load an existing `UmapKmeansResult`; otherwise, a `RuntimeError` is raised.
- A region mask must be generated before `apply_region_mask()`; otherwise, a `RuntimeError` is raised.
- The mask shape passed to `apply_region_mask()` must match the spatial dimensions of the data. If the mask retains no pixels, a `ValueError` is raised.
- UMAP/KMeans supports imzML and spectra Zarr (`MSDataManagerZarr`). For ion-image data, a `TypeError` is raised. `apply_region_mask()` supports all of these formats.

## References

- [`segmentation/segmentation_pipeline.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/segmentation_pipeline.py): `SegmentationPipeline` and `UmapKmeansResult`
- [`segmentation/umap_kmeans.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/umap_kmeans.py): UMAP/KMeans analysis and spatial-image output
- [`segmentation/cluster_segmentation.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/cluster_segmentation.py): cluster-region removal, outer-background removal, and target-region retention
- [`segmentation/region_mask.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/segmentation/region_mask.py): spatial-mask application and data writing
