"""UMAP/KMeans feature analysis for MSI data."""

from __future__ import annotations

import json
import math
from importlib.metadata import version
from pathlib import Path
from time import perf_counter
from typing import Any, Iterator, Literal

import matplotlib
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numba
import numpy as np
import zarr
from pynndescent import NNDescent
from sklearn.cluster import KMeans
from sklearn.preprocessing import MinMaxScaler
from threadpoolctl import threadpool_info
from umap.umap_ import UMAP

from massflow.concurrency import (
    get_allocation,
    get_status,
    phase,
    resolve_compute_workers,
)

from massflow.data_manager import (
    MSDataManagerImzML,
    MSDataManagerZarr,
    ZARR_MODE_CONTINUOUS,
)
from massflow.msi_zarr.schema import single_chunk_shape
from massflow.segmentation.segmentation_pipeline import (
    KMeansInit,
    TAB20_COLOR_NAMES,
    UmapKmeansResult,
)
from massflow.tools.logger import get_logger
from massflow.tools.read_matrix import filter_target_indices

logger = get_logger("massflow.segmentation.feature_analysis")


def _sanitize_spectra(matrix: np.ndarray, row_chunk_size: int = 128) -> np.ndarray:
    """Zero non-finite intensities before filtering empty spectra."""
    for row_start in range(0, matrix.shape[0], row_chunk_size):
        rows = slice(row_start, row_start + row_chunk_size)
        if np.isfinite(matrix[rows]).all():
            continue
        # 连续读取 .ibd 时可能返回只读视图，仅在需要清洗时复制当前批次。
        if not matrix.flags.writeable:
            matrix = matrix.copy()
        np.nan_to_num(matrix[rows], copy=False, nan=0.0, posinf=0.0, neginf=0.0)
    return matrix


# ---------------------------------------------------------------------------
# Low-level algorithm functions
# ---------------------------------------------------------------------------

# --- UMAP ------------------------------------------------------------------
class _FullFitUMAP(UMAP):
    """Discard the query index once UMAP has constructed the fuzzy graph."""

    def _fit_embed_data(self, X, n_epochs, init, random_state, **kwargs):
        # UMAP 0.6.0 在模糊近邻图构建完成后、嵌入初始化前调用此方法。
        # 全量拟合无需再调用 transform，此时释放索引可降低初始化和优化阶段的内存占用，
        # 同时保留 UMAP 原生的参数校验、近邻搜索和随机数生成顺序。
        # 升级 UMAP 时需复核此方法的调用时机，并确认后续拟合步骤不依赖
        # 内部属性 _knn_search_index。
        self._knn_search_index = None
        if self.verbose:
            logger.info("UMAP full fit released the search index before initialization.")
        return super()._fit_embed_data(X, n_epochs, init, random_state, **kwargs)


def _prepare_umap_transform(reducer: UMAP, query_rows: int) -> None:
    """Configure the fresh PyNNDescent index once, just before the first query."""
    index = reducer._knn_search_index  # pylint: disable=protected-access
    if isinstance(index, NNDescent):
        index.parallel_batch_queries = (
            reducer.random_state is None and query_rows > 1 and numba.get_num_threads() > 1
        )
        # The fitted graph is complete. Diversify in place and drop construction data.
        index.compressed = True
        started = perf_counter()
        index.prepare()
        if index.verbose:
            logger.info(
                "UMAP query index prepared in %.2fs parallel_batch_queries=%s compressed=%s",
                perf_counter() - started, index.parallel_batch_queries, index.compressed,
            )


def _create_umap_reducer(
    *,
    full_fit: bool,
    n_components: int,
    metric: str,
    n_neighbors: int,
    min_dist: float,
    spread: float,
    n_epochs: int | None,
    learning_rate: float,
    umap_init: str | np.ndarray,
    umap_compatibility_layout: bool,
    umap_anchor_sample_size: int,
    umap_verbose: bool,
    repulsion_strength: float,
    negative_sample_rate: int,
    random_state: int | None,
) -> UMAP:
    """Create the UMAP reducer used by feature analysis."""
    recursive_init_kwds = None
    if isinstance(umap_init, str) and (
        umap_init == "recursive" or (umap_init == "auto" and not umap_compatibility_layout)
    ):
        if (
            isinstance(umap_anchor_sample_size, bool)
            or not isinstance(umap_anchor_sample_size, (int, np.integer))
            or umap_anchor_sample_size < 1
        ):
            raise ValueError("umap_anchor_sample_size must be a positive integer.")
        recursive_init_kwds = {"anchor_sample_size": umap_anchor_sample_size}

    # -1 keeps UMAP's own default (use the calling thread's numba mask); a
    # positive allocation is applied by UMAP itself during fit.
    umap_jobs = get_allocation("compute", default=-1)
    if umap_jobs > 0:
        umap_jobs = resolve_compute_workers(umap_jobs)
    reducer_type = _FullFitUMAP if full_fit else UMAP
    return reducer_type(
        compatibility_layout=umap_compatibility_layout,
        metric=metric,
        output_metric="euclidean",
        n_components=n_components,
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        spread=spread,
        n_epochs=n_epochs,
        learning_rate=learning_rate,
        # UMAP validates ndarray initial coordinates as well as method names.
        init=umap_init,  # pyright: ignore[reportArgumentType]
        recursive_init_kwds=recursive_init_kwds,
        repulsion_strength=repulsion_strength,
        negative_sample_rate=negative_sample_rate,
        random_state=random_state,
        n_jobs=umap_jobs,
        verbose=umap_verbose,
        force_approximation_algorithm=True,
    )


def _log_umap_fit(reducer: UMAP, matrix: np.ndarray) -> None:
    """Report the calling thread's limits inside the active UMAP phase."""
    packages = ("umap-learn", "pynndescent", "numba", "numpy", "scipy", "scikit-learn", "threadpoolctl")
    logger.info("UMAP dependencies %s", " ".join(f"{name}={version(name)}" for name in packages))
    status = get_status()
    numba_threads = numba.get_num_threads()
    try:
        threading_layer = numba.threading_layer()
    except ValueError:
        threading_layer = "uninitialized"
    logger.info(
        "UMAP thread limits budget=%s effective_budget=%s compute=%s requested_n_jobs=%s "
        "numba_threads=%s numba_max=%s threading_layer=%s native_pools=%s",
        status["budget"], status["effective_budget"], get_allocation("compute"), reducer.n_jobs,
        numba_threads,
        numba.config.NUMBA_NUM_THREADS,  # type: ignore[attr-defined]  # pylint: disable=no-member
        threading_layer,
        [(pool["user_api"], pool["prefix"], pool["num_threads"]) for pool in threadpool_info()],
    )
    init = reducer.init
    logger.info(
        "UMAP fit shape=%s dtype=%s matrix_mib=%.2f metric=%s n_neighbors=%s n_components=%s "
        "init=%s compatibility_layout=%s recursive_init_kwds=%s random_state=%s n_epochs=%s "
        "force_approximation_algorithm=%s verbose=%s",
        matrix.shape, matrix.dtype, matrix.nbytes / 2**20, reducer.metric, reducer.n_neighbors,
        reducer.n_components, f"array{init.shape}" if isinstance(init, np.ndarray) else init,
        reducer.compatibility_layout, reducer.recursive_init_kwds, reducer.random_state, reducer.n_epochs,
        reducer.force_approximation_algorithm, reducer.verbose,
    )


@phase("umap")
def compute_streaming_umap_embeddings(
    data_manager: MSDataManagerImzML | MSDataManagerZarr,
    *,
    n_components: int = 3,
    metric: str = "cosine",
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
    sample_ratio: float = 1.0,
    transform_batch_size: int = 512,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute UMAP embeddings with sample-fit and batch-transform.

    ``n_epochs=None`` lets UMAP choose the training length. An array passed as
    ``umap_init`` supplies one initial embedding vector per fitted row.
    ``umap_compatibility_layout=True`` selects legacy layout settings. Pair it with
    ``umap_init="spectral"`` to use the previous initialization method as well.
    ``umap_anchor_sample_size`` caps the fitted rows used for recursive PCA initialization.
    ``umap_verbose`` logs runtime settings and enables native fit progress.
    """
    if not isinstance(data_manager, (MSDataManagerImzML, MSDataManagerZarr)):
        raise TypeError(
            "UMAP requires MSDataManagerImzML or MSDataManagerZarr. "
            "Use output_format='spectra_zarr' for preprocessing."
        )
    if not _is_continuous(data_manager):
        raise ValueError("Data must have a continuous/shared m/z axis for UMAP/KMeans analysis.")

    reducer = _create_umap_reducer(
        full_fit=sample_ratio == 1.0,
        n_components=n_components,
        metric=metric,
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        spread=spread,
        n_epochs=n_epochs,
        learning_rate=learning_rate,
        umap_init=umap_init,
        umap_compatibility_layout=umap_compatibility_layout,
        umap_anchor_sample_size=umap_anchor_sample_size,
        umap_verbose=umap_verbose,
        repulsion_strength=repulsion_strength,
        negative_sample_rate=negative_sample_rate,
        random_state=random_state,
    )
    read_started = perf_counter()
    sample_matrix, full_coordinates, sample_indices = _read_umap_sample_matrix(
        data_manager,
        sample_ratio,
        random_state=random_state,
    )

    logger.info(f"UMAP input preparation took {perf_counter() - read_started:.2f}s.")
    logger.info(
        f"Streaming UMAP fit: sample_ratio={sample_ratio}, "
        f"sample_matrix shape={sample_matrix.shape}"
    )
    if sample_matrix.shape[0] < 2:
        raise ValueError("UMAP transform requires at least two non-zero fitted samples.")
    if umap_verbose:
        _log_umap_fit(reducer, sample_matrix)
    fit_started = perf_counter()
    # Spectra are already finite. UMAP uses the same flag for user-supplied initial coordinates.
    reducer.fit(sample_matrix, ensure_all_finite=isinstance(umap_init, np.ndarray))
    del sample_matrix
    logger.info(f"UMAP fit took {perf_counter() - fit_started:.2f}s.")
    if umap_verbose:
        logger.info("UMAP fit completed n_jobs=%s", reducer.n_jobs)
    if sample_indices is None:
        embeddings = np.asarray(reducer.embedding_, dtype=np.float32)
        del reducer
        return _finalize_umap_embeddings(embeddings, full_coordinates)

    transform_started = perf_counter()
    if umap_verbose:
        # Keep MassFlow's batch progress instead of printing an epoch bar per query.
        reducer.set_params(verbose=False, tqdm_kwds={"disable": True})
        logger.info("UMAP transform started batch_size=%s", transform_batch_size)
    embeddings, coordinates = _transform_unseen_spectra(
        data_manager, reducer, sample_indices, batch_size=transform_batch_size,
    )
    del reducer
    logger.info(
        f"UMAP transform (including index preparation) took "
        f"{perf_counter() - transform_started:.2f}s."
    )
    return _finalize_umap_embeddings(embeddings, coordinates)


def _read_umap_sample_matrix(
    data_manager: MSDataManagerImzML | MSDataManagerZarr,
    sample_ratio: float,
    *,
    random_state: int | None,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray | None]:
    """Read training spectra, optional full coordinates and fitted source IDs."""
    if sample_ratio == 1.0:
        sample_matrix, coordinates = _read_full_spectra_matrix(data_manager, batch_size=4096)
        return sample_matrix, coordinates, None
    if isinstance(data_manager, MSDataManagerImzML):
        matrix, indices = _read_imzml_sample_matrix(
            data_manager, sample_ratio, random_state=random_state,
        )
    else:
        matrix, indices = _read_spectra_zarr_sample_matrix(
            data_manager, sample_ratio, random_state=random_state,
        )
    return matrix, None, indices


def _transform_unseen_spectra(
    data_manager: MSDataManagerImzML | MSDataManagerZarr,
    reducer: UMAP,
    sample_indices: np.ndarray,
    *,
    batch_size: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Reuse fitted source rows and pack only unseen spectra into query batches."""
    if isinstance(data_manager, MSDataManagerImzML):
        source_indices = filter_target_indices(
            data_manager.parser.coordinates, data_manager.target_locs,
        )
    else:
        source_indices = data_manager._target_indices()  # pylint: disable=protected-access
    # Both sample readers retain increasing source IDs after zero filtering.
    fit_embedding = np.asarray(reducer.embedding_, dtype=np.float32)
    embeddings = np.empty((source_indices.size, fit_embedding.shape[1]), dtype=np.float32)
    batches = data_manager.matrix_generator(batch_size=batch_size, include_mz=False)
    batch = next(batches, None)
    if batch is None:
        raise ValueError("No non-zero spectra found during transform.")
    coordinates = np.empty((source_indices.size, 2), dtype=np.asarray(batch[3]).dtype)
    capacity = min(batch_size, source_indices.size - sample_indices.size)
    query = np.empty((capacity, np.asarray(batch[1]).shape[1]), dtype=np.float32)
    query_positions = np.empty(capacity, dtype=np.intp)
    source_cursor = output_cursor = filled = calls = transformed_rows = reused_rows = 0
    batch_number = 0
    total_batches = max(1, math.ceil(source_indices.size / batch_size))

    def flush(count: int) -> None:
        nonlocal calls, transformed_rows
        if calls == 0:
            _prepare_umap_transform(reducer, count)
        embeddings[query_positions[:count]] = reducer.transform(query[:count], ensure_all_finite=False)
        calls += 1
        transformed_rows += count

    while batch is not None:
        _, intensity_matrix, _, batch_coordinates = batch
        batch_number += 1
        intensity = _sanitize_spectra(np.asarray(intensity_matrix, dtype=np.float32))
        end = source_cursor + intensity.shape[0]
        indices = source_indices[source_cursor:end]
        source_cursor = end
        nonzero = np.flatnonzero(np.any(intensity, axis=1))
        indices = indices[nonzero]
        output_end = output_cursor + indices.size
        coordinates[output_cursor:output_end] = np.asarray(batch_coordinates)[nonzero, :2]
        positions = np.searchsorted(sample_indices, indices)
        fitted = positions < sample_indices.size
        fitted[fitted] = sample_indices[positions[fitted]] == indices[fitted]
        embeddings[output_cursor + np.flatnonzero(fitted)] = fit_embedding[positions[fitted]]
        reused_rows += int(np.count_nonzero(fitted))
        unseen = np.flatnonzero(~fitted)
        offset = 0
        while offset < unseen.size:
            take = min(capacity - filled, unseen.size - offset)
            selected = unseen[offset:offset + take]
            # Indices come from this batch. Avoid buffering a second copy of the selected rows.
            np.take(intensity, nonzero[selected], axis=0, out=query[filled:filled + take], mode="clip")
            query_positions[filled:filled + take] = output_cursor + selected
            filled += take
            offset += take
            if filled == capacity:
                flush(filled)
                filled = 0
        output_cursor = output_end
        if batch_number % max(1, total_batches // 10) == 0 or batch_number == total_batches:
            logger.info(f"UMAP source batches: {batch_number}/{total_batches}.")
        batch = next(batches, None)
    if filled:
        flush(filled)
    logger.info(
        f"UMAP reused {reused_rows} fit rows; transformed {transformed_rows} "
        f"unseen rows in {calls} batches."
    )
    return embeddings[:output_cursor], coordinates[:output_cursor]


def _finalize_umap_embeddings(
    embeddings: np.ndarray,
    coordinates: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Deduplicate spectra coordinates and scale UMAP embeddings to RGB range."""
    if coordinates is None:
        raise ValueError("UMAP coordinates are missing.")
    embeddings, coordinates = _deduplicate_last_by_xy(embeddings, coordinates)

    scaler = MinMaxScaler()
    scaled = scaler.fit_transform(embeddings).astype(np.float32)  # type: ignore
    for component in np.flatnonzero(scaler.data_range_ > 0):
        # 仅在单列副本上计算分位数，避免重排像素或复制整张嵌入矩阵。
        p5, p95 = np.nanpercentile(embeddings[:, component].copy(), (5, 95), overwrite_input=True)
        ratio = (p95 - p5) / scaler.data_range_[component]
        if ratio < 0.01:
            logger.warning(
                "UMAP component %d has a P5-P95 span of %.4g%% of its full range "
                "(below 1%%, min=%.6g, P5=%.6g, P95=%.6g, max=%.6g). "
                "Extreme values may reduce RGB contrast and affect KMeans clustering.",
                component + 1, ratio * 100, scaler.data_min_[component], p5, p95, scaler.data_max_[component],
            )
    return scaled, coordinates


# --- KMeans ----------------------------------------------------------------
def kmeans_clustering(
    embeddings: np.ndarray,
    *,
    n_clusters: int = 10,
    kmeans_init: KMeansInit = "k-means++",
    n_init: int | Literal["auto"] = "auto",
    max_iter: int = 300,
    tol: float = 1e-4,
    algorithm: Literal["lloyd", "elkan"] = "lloyd",
    random_state: int | None = None,
) -> np.ndarray:
    """Perform KMeans clustering on embeddings.

    With ``n_init="auto"``, scikit-learn chooses the number of runs from
    ``kmeans_init``. The default ``"k-means++"`` uses one run.
    """
    logger.info(f"Performing KMeans clustering with {n_clusters} clusters.")

    if isinstance(kmeans_init, str) or callable(kmeans_init):
        init = kmeans_init
    else:
        init = np.asarray(kmeans_init)
    with phase("kmeans"):
        clusters = KMeans(
            n_clusters=n_clusters,
            init=init, # type: ignore
            n_init=n_init,
            max_iter=max_iter,
            tol=tol,
            algorithm=algorithm,
            random_state=random_state,
        ).fit_predict(embeddings)

    return clusters


# ---------------------------------------------------------------------------
# Data loading helpers
# ---------------------------------------------------------------------------
#
# Backend helpers are intentionally grouped by data-manager type.  Each backend
# should provide:
#   1. a sample reader for UMAP fit
#   2. a batch iterator for full UMAP fit


def _read_full_spectra_matrix(
    data_manager: MSDataManagerImzML | MSDataManagerZarr,
    *,
    batch_size: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Fill one allocation instead of retaining and stacking all spectra batches."""
    if isinstance(data_manager, MSDataManagerImzML):
        # Use the same spatial selection as matrix_generator, independent of ms.
        source_indices = filter_target_indices(
            data_manager.parser.coordinates, data_manager.target_locs,
        )
        batches = _iter_imzml_matrix_batches(data_manager, batch_size=batch_size)
    else:
        source_indices = data_manager._target_indices()  # pylint: disable=protected-access
        batches = _iter_spectra_zarr_matrix_batches(data_manager, batch_size=batch_size)
    n_spectra = source_indices.size
    del source_indices

    batch = next(batches, None)
    if batch is None:
        raise ValueError("No non-zero spectra found.")
    matrix = np.empty((n_spectra, batch[0].shape[1]), dtype=np.float32)
    coordinates = np.empty((n_spectra, batch[1].shape[1]), dtype=batch[1].dtype)
    row_start = 0
    while batch is not None:
        batch_matrix, batch_coords = batch
        row_end = row_start + batch_matrix.shape[0]
        matrix[row_start:row_end] = batch_matrix
        coordinates[row_start:row_end] = batch_coords
        row_start = row_end
        batch = next(batches, None)

    # Both arrays own their buffers; no views escape before shrinking zero rows.
    if row_start < n_spectra:
        matrix.resize((row_start, matrix.shape[1]))
        coordinates.resize((row_start, coordinates.shape[1]))
    return matrix, coordinates


# --- imzML backend ---------------------------------------------------------
#
# imzML samples source pixel IDs with a shared .ibd handle, then uses the
# data manager's matrix_generator for sequential batch transforms.
def _read_imzml_sample_matrix(
    manager: MSDataManagerImzML,
    sample_ratio: float,
    *,
    random_state: int | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Randomly sample spectra and return their matrix and source pixel IDs."""
    if sample_ratio <= 0 or sample_ratio > 1:
        raise ValueError("sample_ratio must be in (0, 1].")

    available_indices = filter_target_indices(manager.parser.coordinates, manager.target_locs)
    n_spectra = available_indices.size
    n_features = len(manager.ms.shared_mz_list)  # type: ignore
    sample_count = max(1, int(np.ceil(n_spectra * sample_ratio)))

    rng = np.random.default_rng(random_state)
    sample_positions = np.sort(rng.choice(n_spectra, size=sample_count, replace=False))
    sample_indices = available_indices[sample_positions]

    sample_matrix = np.empty((sample_count, n_features), dtype=np.float32)
    source_indices = np.empty(sample_count, dtype=np.int64)
    row_count = 0
    reader = manager.reader
    with open(manager.ibd_filepath, "rb") as file_handle:
        for idx in sample_indices:
            _, raw_intensity = reader.read_spectrum_from_file(file_handle, int(idx))
            sample_matrix[row_count] = raw_intensity[:n_features]
            _sanitize_spectra(sample_matrix[row_count:row_count + 1])
            if np.any(sample_matrix[row_count]):
                source_indices[row_count] = idx
                row_count += 1

    if row_count == 0:
        raise ValueError("All sampled spectra are zero; cannot build sample matrix.")
    if row_count < sample_count:
        sample_matrix.resize((row_count, n_features))
        source_indices.resize(row_count)
    return sample_matrix, source_indices


def _iter_imzml_matrix_batches(
    manager: MSDataManagerImzML,
    *,
    batch_size: int = 256,
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """Yield ``(batch_matrix, batch_coordinates)`` from *manager.matrix_generator*."""
    for _, intensity_matrix, _lengths, coordinates in manager.matrix_generator(
        batch_size=batch_size, include_mz=False,
    ):
        intensity = _sanitize_spectra(np.asarray(intensity_matrix, dtype=np.float32))
        coords = np.asarray(coordinates)[:, :2]

        nonzero_mask = np.any(intensity, axis=1)
        if not np.any(nonzero_mask):
            continue

        if np.all(nonzero_mask):
            yield intensity, coords
        else:
            yield intensity[nonzero_mask], coords[nonzero_mask]


def _deduplicate_last_by_xy(
    values: np.ndarray,
    coordinates: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Keep only the *last* occurrence of each unique (x, y) coordinate."""
    xy = coordinates[:, :2].astype(np.int64, copy=False)
    n = xy.shape[0]

    last: dict[tuple[int, int], int] = {}
    for i in range(n):
        last[(int(xy[i, 0]), int(xy[i, 1]))] = i

    keep = np.array(sorted(last.values()), dtype=np.intp)
    return values[keep], coordinates[keep]


# --- Pixel-major spectra Zarr backend --------------------------------------


def _read_spectra_zarr_sample_matrix(
    manager: MSDataManagerZarr,
    sample_ratio: float,
    *,
    random_state: int | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Read sampled spectra and their source IDs from a pixel-major Zarr store."""
    if sample_ratio <= 0 or sample_ratio > 1:
        raise ValueError("sample_ratio must be in (0, 1].")

    source_indices = manager._target_indices()  # pylint: disable=protected-access
    n_spectra = int(source_indices.size)
    if n_spectra == 0:
        raise ValueError("No spectra found in the selected spatial region.")

    sample_count = max(1, int(np.ceil(n_spectra * sample_ratio)))
    rng = np.random.default_rng(random_state)
    sample_positions = np.sort(
        rng.choice(n_spectra, size=sample_count, replace=False)
    )
    sample_indices = source_indices[sample_positions]

    reader = manager._require_reader()  # pylint: disable=protected-access
    n_features = reader.n_ions
    sample_matrix = np.empty((sample_count, n_features), dtype=np.float32)
    row_count = 0
    for batch_start in range(0, sample_count, 4096):
        batch_end = min(sample_count, batch_start + 4096)
        indices = sample_indices[batch_start:batch_end]
        _, intensity_flat, _lengths, _coordinates = reader.read_flat_batch(
            indices,
            include_mz=False,
        )
        batch = np.asarray(intensity_flat, dtype=np.float32).reshape(indices.size, n_features)
        batch = _sanitize_spectra(batch)
        nonzero = np.flatnonzero(np.any(batch, axis=1))
        end = row_count + nonzero.size
        if nonzero.size == indices.size:
            sample_matrix[row_count:end] = batch
        else:
            np.take(batch, nonzero, axis=0, out=sample_matrix[row_count:end], mode="clip")
        sample_indices[row_count:end] = indices[nonzero]
        row_count = end

    if row_count == 0:
        raise ValueError("All sampled spectra are zero; cannot build sample matrix.")
    if row_count < sample_count:
        sample_matrix.resize((row_count, n_features))
    return sample_matrix, sample_indices[:row_count]


def _iter_spectra_zarr_matrix_batches(
    manager: MSDataManagerZarr,
    *,
    batch_size: int = 256,
) -> Iterator[tuple[np.ndarray, np.ndarray]]:
    """Yield nonzero spectrum matrices from a pixel-major Zarr store."""
    for _, intensity_matrix, _lengths, coordinates in manager.matrix_generator(
        batch_size=batch_size,
        include_mz=False,
    ):
        intensity = _sanitize_spectra(np.asarray(intensity_matrix, dtype=np.float32))
        coords = np.asarray(coordinates)[:, :2]

        nonzero_mask = np.any(intensity, axis=1)
        if not np.any(nonzero_mask):
            continue

        if np.all(nonzero_mask):
            yield intensity, coords
        else:
            yield intensity[nonzero_mask], coords[nonzero_mask]


# ---------------------------------------------------------------------------
# Spatial image construction
# ---------------------------------------------------------------------------

def _infer_spatial_params(
    coordinates: np.ndarray,
    *,
    width: int | None = None,
    height: int | None = None,
) -> tuple[np.ndarray, np.ndarray, bool, int, int]:
    """Shared coordinate parsing for image builders.

    Returns ``(scatter_x, scatter_y, zero_based, width, height)``.
    """
    xy = coordinates[:, :2].astype(np.int64, copy=False)
    xs = xy[:, 0]
    ys = xy[:, 1]
    zero_based = bool(
        (xs.size > 0 and int(xs.min()) == 0)
        or (ys.size > 0 and int(ys.min()) == 0)
    )
    if width is None:
        width = int(xs.max()) + 1 if zero_based else int(xs.max())
    if height is None:
        height = int(ys.max()) + 1 if zero_based else int(ys.max())
    if width <= 0 or height <= 0:
        raise ValueError(f"Invalid image dimensions: width={width}, height={height}")

    scatter_x = xs if zero_based else xs - 1
    scatter_y = ys if zero_based else ys - 1
    return scatter_x, scatter_y, zero_based, width, height


def build_umap_image(
    scaled_embedding: np.ndarray,
    coordinates: np.ndarray,
    *,
    width: int | None = None,
    height: int | None = None,
) -> np.ndarray:
    """Map a scaled embedding to an RGBA spatial image from its first three components.

    Components beyond the third are not drawn.  A two-component embedding fills
    the red and green channels, and a one-component embedding is drawn in grayscale.
    """
    n_components = scaled_embedding.shape[1]
    if n_components < 1:
        raise ValueError(f"UMAP image requires at least one component, got {n_components}.")
    if n_components > 3:
        logger.info(f"UMAP image shows the first 3 of {n_components} components.")

    scatter_x, scatter_y, _, w, h = _infer_spatial_params(
        coordinates, width=width, height=height,
    )

    n_drawn = min(n_components, 3)
    rgb = np.zeros((scaled_embedding.shape[0], 3), dtype=scaled_embedding.dtype)
    if n_components == 1:
        rgb[...] = scaled_embedding
    else:
        rgb[:, :n_drawn] = scaled_embedding[:, :n_drawn]
    np.clip(rgb, 0.0, 1.0, out=rgb)
    rgba_uint8 = np.full((scaled_embedding.shape[0], 4), 255, dtype=np.uint8)
    rgba_uint8[:, :3] = (rgb * 255).astype(np.uint8)

    image = np.zeros((h, w, 4), dtype=np.uint8)
    valid = (scatter_x >= 0) & (scatter_x < w) & (scatter_y >= 0) & (scatter_y < h)
    image[scatter_y[valid], scatter_x[valid]] = rgba_uint8[valid]

    return image


def build_kmeans_image(
    labels: np.ndarray,
    coordinates: np.ndarray,
    *,
    n_clusters: int,
    width: int | None = None,
    height: int | None = None,
) -> np.ndarray:
    """Map cluster labels to a colour-coded RGBA spatial image."""
    scatter_x, scatter_y, _, w, h = _infer_spatial_params(
        coordinates, width=width, height=height,
    )

    palette = _tab20_rgb_palette(n_clusters)
    colors = palette[labels]
    rgba = np.full((colors.shape[0], 4), 255, dtype=np.uint8)
    rgba[:, :3] = colors

    image = np.zeros((h, w, 4), dtype=np.uint8)
    valid = (scatter_x >= 0) & (scatter_x < w) & (scatter_y >= 0) & (scatter_y < h)
    image[scatter_y[valid], scatter_x[valid]] = rgba[valid]

    return image


def build_kmeans_label_image(
    labels: np.ndarray,
    coordinates: np.ndarray,
    *,
    width: int | None = None,
    height: int | None = None,
) -> np.ndarray:
    """Map cluster labels to a spatial integer-label image."""
    scatter_x, scatter_y, _, w, h = _infer_spatial_params(
        coordinates, width=width, height=height,
    )

    image = np.full((h, w), -1, dtype=np.int32)
    valid = (scatter_x >= 0) & (scatter_x < w) & (scatter_y >= 0) & (scatter_y < h)
    image[scatter_y[valid], scatter_x[valid]] = labels[valid]

    return image


def _tab20_label_colors(n_clusters: int) -> dict[int, str]:
    """Build the human-readable label-to-colour mapping for KMeans results."""
    return {label: TAB20_COLOR_NAMES[label] for label in range(n_clusters)}


def _tab20_rgb_palette(n_clusters: int) -> np.ndarray:
    """Return the tab20 RGB palette used by KMeans labels."""
    tab20_colors = matplotlib.colormaps["tab20"].colors  # type: ignore
    palette = (np.asarray(tab20_colors)[:, :3] * 255).astype(np.uint8)
    if n_clusters > len(palette):
        raise ValueError(f"n_clusters must be <= {len(palette)}.")
    return palette


# ---------------------------------------------------------------------------
# High-level orchestration
# ---------------------------------------------------------------------------


def _validate_umap_parameters(
    n_components: int,
    sample_ratio: float,
    transform_batch_size: int | None,
) -> None:
    if n_components % 1 != 0 or n_components < 1:
        raise ValueError(f"n_components must be a positive integer, got {n_components}.")
    if sample_ratio <= 0 or sample_ratio > 1:
        raise ValueError("sample_ratio must be in (0, 1].")
    if transform_batch_size is not None and transform_batch_size <= 0:
        raise ValueError("transform_batch_size must be a positive integer or None.")


def _validate_parameters(
    n_components: int,
    sample_ratio: float,
    transform_batch_size: int | None,
    n_clusters: int,
) -> None:
    _validate_umap_parameters(
        n_components,
        sample_ratio,
        transform_batch_size,
    )
    if n_clusters <= 0 or n_clusters > 20:
        raise ValueError("n_clusters must be in the range [1, 20] for tab20 color mapping.")

def _is_continuous(data_manager: MSDataManagerImzML | MSDataManagerZarr) -> bool:
    """Heuristic check for continuous/shared m/z axis."""
    if isinstance(data_manager, MSDataManagerZarr):
        return data_manager.storage_mode == ZARR_MODE_CONTINUOUS
    meta = getattr(getattr(data_manager, "ms", None), "meta", None)
    continuous = getattr(meta, "continuous", None)
    if continuous is True:
        return True
    return False

def _get_spatial_dimensions(data_manager: MSDataManagerImzML | MSDataManagerZarr) -> tuple[int | None, int | None]:
    """Extract (width, height) from data_manager metadata."""
    meta = getattr(getattr(data_manager, "ms", None), "meta", None)
    w = getattr(meta, "max_count_of_pixels_x", None)
    h = getattr(meta, "max_count_of_pixels_y", None)
    return (int(w) if w else None), (int(h) if h else None)


def _run_umap_stage(
    data_manager: MSDataManagerImzML | MSDataManagerZarr,
    *,
    n_components: int,
    sample_ratio: float,
    transform_batch_size: int | None,
    umap_metric: str,
    n_neighbors: int,
    min_dist: float,
    spread: float,
    n_epochs: int | None,
    learning_rate: float,
    umap_init: str | np.ndarray,
    umap_compatibility_layout: bool,
    umap_anchor_sample_size: int,
    umap_verbose: bool,
    repulsion_strength: float,
    negative_sample_rate: int,
    random_state: int | None,
) -> tuple[np.ndarray, np.ndarray, int | None, int | None]:
    width, height = _get_spatial_dimensions(data_manager)
    batch_size = 1024 if transform_batch_size is None else int(transform_batch_size)
    scaled_embedding, coordinates = compute_streaming_umap_embeddings(
        data_manager,
        n_components=n_components,
        metric=umap_metric,
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        spread=spread,
        n_epochs=n_epochs,
        learning_rate=learning_rate,
        umap_init=umap_init,
        umap_compatibility_layout=umap_compatibility_layout,
        umap_anchor_sample_size=umap_anchor_sample_size,
        umap_verbose=umap_verbose,
        repulsion_strength=repulsion_strength,
        negative_sample_rate=negative_sample_rate,
        random_state=random_state,
        sample_ratio=sample_ratio,
        transform_batch_size=batch_size,
    )
    return scaled_embedding, coordinates, width, height


def _save_rgb_image(
    image: np.ndarray,
    output_path: str | Path,
    *,
    dpi: int,
    legend_handles: list[mpatches.Patch] | None = None,
    show: bool = False,
) -> None:
    output = Path(output_path)
    output.parent.mkdir(parents=True, exist_ok=True)
    pil_kwargs: dict[str, Any] | None = None
    if output.suffix.lower() in {".jpg", ".jpeg"}:
        pil_kwargs = {"quality": 95, "subsampling": 0, "optimize": True}

    if legend_handles is None:
        plt.imsave(
            str(output),
            image,
            dpi=dpi,
            pil_kwargs=pil_kwargs,
        )
        return

    fig, ax = plt.subplots()
    ax.imshow(image)
    ax.axis("off")
    ncol = max(1, math.ceil(len(legend_handles) / 10))
    ax.legend(
        handles=legend_handles,
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        ncol=ncol,
    )
    fig.savefig(
        str(output),
        bbox_inches="tight",
        dpi=dpi,
        transparent=True,
        pil_kwargs=pil_kwargs,
    )
    if show:
        plt.show()
    plt.close(fig)


def _save_umap_result_zarr(
    data_manager: MSDataManagerImzML | MSDataManagerZarr,
    output_path: str | Path,
    scaled_embedding: np.ndarray,
    coordinates: np.ndarray,
) -> Path:
    """Save UMAP arrays inside the source MSI Zarr or a standalone Zarr group."""
    scatter_x, scatter_y, *_ = _infer_spatial_params(coordinates)
    zero_based_coordinates = np.column_stack((scatter_x, scatter_y)).astype(
        np.uint32,
        copy=False,
    )

    if isinstance(data_manager, MSDataManagerZarr):
        zarr_path = Path(data_manager.zarr_filepath)
        root = zarr.open_group(str(zarr_path), mode="r+")
        analysis_group = root.require_group("analysis")
        result_group = analysis_group.require_group("umap")
        overwrite = True
    else:
        zarr_path = Path(output_path).with_suffix(".zarr")
        result_group = zarr.open_group(str(zarr_path), mode="w", zarr_format=3)
        overwrite = False

    scaled_embedding = np.asarray(scaled_embedding)
    result_group.create_array(
        "scaled_embedding",
        data=scaled_embedding,
        chunks=single_chunk_shape(scaled_embedding.shape),
        overwrite=overwrite,
    )
    result_group.create_array(
        "coordinates",
        data=zero_based_coordinates,
        chunks=single_chunk_shape(zero_based_coordinates.shape),
        overwrite=overwrite,
    )
    return zarr_path


def plot_umap_image(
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
) -> np.ndarray:
    """Run UMAP on imzML or spectra Zarr data, save the spatial image, and return it."""
    if save_matrix not in {None, "zarr"}:
        raise ValueError("save_matrix must be None or 'zarr'.")
    _validate_umap_parameters(
        n_components,
        sample_ratio,
        transform_batch_size,
    )
    scaled_embedding, coordinates, width, height = _run_umap_stage(
        data_manager,
        n_components=n_components,
        sample_ratio=sample_ratio,
        transform_batch_size=transform_batch_size,
        umap_metric=umap_metric,
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        spread=spread,
        n_epochs=n_epochs,
        learning_rate=learning_rate,
        umap_init=umap_init,
        umap_compatibility_layout=umap_compatibility_layout,
        umap_anchor_sample_size=umap_anchor_sample_size,
        umap_verbose=umap_verbose,
        repulsion_strength=repulsion_strength,
        negative_sample_rate=negative_sample_rate,
        random_state=random_state,
    )
    umap_img = build_umap_image(
        scaled_embedding,
        coordinates,
        width=width,
        height=height,
    )
    _save_rgb_image(umap_img, output_path, dpi=dpi)
    logger.info(f"UMAP image saved to: {output_path}")
    if save_matrix == "zarr":
        zarr_path = _save_umap_result_zarr(
            data_manager,
            output_path,
            scaled_embedding,
            coordinates,
        )
        result_location = (
            zarr_path / "analysis" / "umap"
            if isinstance(data_manager, MSDataManagerZarr)
            else zarr_path
        )
        logger.info(f"UMAP result matrices saved to: {result_location}")
    return umap_img


def plot_umap_kmeans_image(
    data_manager: MSDataManagerImzML | MSDataManagerZarr,
    *,
    output_dir: str | Path = "./umap_kmeans_output",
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
) -> UmapKmeansResult:
    """Run UMAP/KMeans on imzML or spectra Zarr data with a shared m/z axis."""

    # --- 1. Validate parameters and prepare output directory ------------
    _validate_parameters(n_components, sample_ratio, transform_batch_size, n_clusters)
    if save_matrix not in {None, "npz", "zarr"}:
        raise ValueError("save_matrix must be None, 'npz', or 'zarr'.")

    out = Path(output_dir) if output_dir is not None else Path("./umap_kmeans_output")
    out.mkdir(parents=True, exist_ok=True)

    # --- 2. UMAP embedding ---------------------------------------------
    scaled_embedding, coordinates, width, height = _run_umap_stage(
        data_manager,
        n_components=n_components,
        sample_ratio=sample_ratio,
        transform_batch_size=transform_batch_size,
        umap_metric=umap_metric,
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        spread=spread,
        n_epochs=n_epochs,
        learning_rate=learning_rate,
        umap_init=umap_init,
        umap_compatibility_layout=umap_compatibility_layout,
        umap_anchor_sample_size=umap_anchor_sample_size,
        umap_verbose=umap_verbose,
        repulsion_strength=repulsion_strength,
        negative_sample_rate=negative_sample_rate,
        random_state=random_state,
    )

    # ---- 3. KMeans on the *same* scaled embedding -----------------------
    labels = kmeans_clustering(
        scaled_embedding,
        n_clusters=n_clusters,
        kmeans_init=kmeans_init,
        n_init=n_init,
        max_iter=max_iter,
        tol=tol,
        algorithm=algorithm,
        random_state=random_state,
    )

    # ---- 4. Spatial images ----------------------------------------------
    umap_img = build_umap_image(
        scaled_embedding,
        coordinates,
        width=width,
        height=height,
    )

    kmeans_img = build_kmeans_image(
        labels,
        coordinates,
        n_clusters=n_clusters,
        width=width,
        height=height,
    )
    kmeans_label_img = build_kmeans_label_image(
        labels,
        coordinates,
        width=width,
        height=height,
    )
    label_colors = _tab20_label_colors(n_clusters)
    result = UmapKmeansResult(
        umap_image=umap_img,
        kmeans_image=kmeans_img,
        kmeans_label_image=kmeans_label_img,
        label_colors=label_colors,
    )

    # ---- 5. Save outputs ------------------------------------------------
    if save_images:
        _save_rgb_image(umap_img, out / "umap_image.png", dpi=dpi)
        palette = _tab20_rgb_palette(n_clusters)
        legend_handles = [
            mpatches.Patch(color=tuple(palette[i] / 255), label=str(i))
            for i in range(n_clusters)
        ]
        _save_rgb_image(kmeans_img, out / "kmeans_image.png", dpi=dpi, legend_handles=legend_handles, show=show)

    if save_matrix == "zarr":
        result_group = zarr.open_group(str(out / "umap_kmeans_result.zarr"), mode="w")
        result_group.create_array(
            "umap_image",
            data=result.umap_image,
            chunks=single_chunk_shape(result.umap_image.shape),
        )
        result_group.create_array(
            "kmeans_image",
            data=result.kmeans_image,
            chunks=single_chunk_shape(result.kmeans_image.shape),
        )
        result_group.create_array(
            "kmeans_label_image",
            data=result.kmeans_label_image,
            chunks=single_chunk_shape(result.kmeans_label_image.shape),
        )
        result_group.attrs["format"] = "massflow_feature_analysis"
        result_group.attrs["label_colors"] = {
            str(label): color_name for label, color_name in result.label_colors.items()
        }
        (out / "kmeans_label_colors.json").write_text(
            json.dumps(result.label_colors, indent=2),
            encoding="utf-8",
        )
    elif save_matrix == "npz":
        color_items = sorted(result.label_colors.items())
        np.savez_compressed(
            out / "umap_kmeans_result.npz",
            umap_image=result.umap_image,
            kmeans_image=result.kmeans_image,
            kmeans_label_image=result.kmeans_label_image,
            label_color_labels=np.asarray([label for label, _ in color_items], dtype=np.int32),
            label_color_names=np.asarray([color_name for _, color_name in color_items]),
        )
        (out / "kmeans_label_colors.json").write_text(
            json.dumps(result.label_colors, indent=2),
            encoding="utf-8",
        )

    logger.info(f"UMAP/KMeans analysis complete. Output: {out}")
    result.print_label_colors()
    return result
