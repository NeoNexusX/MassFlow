"""用于共享 m/z 特征轴上加合物过滤的 Numba 内核。"""

import numpy as np
from numba import njit, prange

from massflow.tools.funs import lengths_to_offsets


# ---------------------------------------------------------------------------
# 中性质量分组
# ---------------------------------------------------------------------------


@njit(cache=True)
def group_agreeing_masses_jit(
    masses: np.ndarray, ppm: float, mzabs: float
) -> np.ndarray:
    """找出彼此吻合的中性质量，每行返回一组在 ``masses`` 中的 ``[起, 止)`` 下标。

    ``masses`` 必须升序。同组内最大与最小质量之差不超过
    ``2 * ppm * 1e-6 * 质量 + mzabs``，即一维全连接聚类。有序数据上这样的组
    必然是连续区间，因此不需要距离矩阵：从单点区间开始，反复合并总跨度最小的
    一对相邻区间，直到跨度超过容差。

    容差按整数质量窗口计算，取窗口内质量的均值。窗口下边界附近的质量会与上一窗口
    末尾一起比较，所以跨整数边界的组不会被拆开。小于 2 的质量不参与。

    只返回至少含两个质量的组，按窗口和质量升序排列，不重复。
    """
    n = masses.size
    groups = np.empty((n, 2), dtype=np.int64)
    found = 0
    previous_window = 0  # 上一窗口的第一组在 groups 中的位置

    lowest = int(np.searchsorted(masses, 2.0))
    own_start = lowest
    while own_start < n:
        window = np.floor(masses[own_start])
        stop = int(np.searchsorted(masses, window + 1.0))
        reach = 2.0 * ppm * 1e-6 * window + mzabs
        start = own_start
        if masses[own_start] < window + reach:
            borrow_from = max(lowest, int(np.searchsorted(masses, window - 1.0)))
            while start > borrow_from and masses[start - 1] > window - reach:
                start -= 1
        tolerance = 2.0 * ppm * 1e-6 * np.mean(masses[start:stop]) + mzabs

        # 第 k 个区间是 edges[k]:edges[k + 1]，合并相邻区间等于删去中间的边界。
        edges = np.arange(start, stop + 1)
        n_runs = stop - start
        while n_runs > 1:
            best = 0
            best_span = np.inf
            for k in range(n_runs - 1):
                span = masses[edges[k + 2] - 1] - masses[edges[k]]
                if span < best_span:
                    best = k
                    best_span = span
            if best_span > tolerance:
                break
            for k in range(best + 1, n_runs):
                edges[k] = edges[k + 1]
            n_runs -= 1

        this_window = found
        for k in range(n_runs):
            if edges[k + 1] - edges[k] < 2:
                continue
            is_known = False
            if edges[k] < own_start:  # 只有借自上一窗口的质量才可能重复成组
                for g in range(previous_window, this_window):
                    if groups[g, 0] == edges[k] and groups[g, 1] == edges[k + 1]:
                        is_known = True
            if not is_known:
                groups[found, 0] = edges[k]
                groups[found, 1] = edges[k + 1]
                found += 1

        previous_window = this_window
        own_start = stop

    return groups[:found].copy()


# ---------------------------------------------------------------------------
# 分批累积候选峰对的 Pearson 统计量
# ---------------------------------------------------------------------------


@njit(parallel=True, cache=True)
def update_pair_statistics_flat_parallel_jit(
    intensity_flat: np.ndarray,
    lengths: np.ndarray,
    left_peak_indices: np.ndarray,
    right_peak_indices: np.ndarray,
    counts: np.ndarray,
    mean_left: np.ndarray,
    mean_right: np.ndarray,
    m2_left: np.ndarray,
    m2_right: np.ndarray,
    comoment: np.ndarray,
) -> None:
    """用一个批次原地更新候选峰对的 Pearson 统计量。

    每个峰对在批内使用 Welford 算法计算均值、离差平方和与
    co-moment，再使用 Chan 合并公式更新跨批次状态。若某个峰索引超出
    当前谱长，该谱上的强度按 0.0 处理。

    ``counts``、``mean_left``、``mean_right``、``m2_left``、
    ``m2_right`` 和 ``comoment`` 的每个元素对应一个峰对。
    最终可以通过 ``comoment / sqrt(m2_left * m2_right)`` 计算
    Pearson 相关系数。
    """
    offsets = lengths_to_offsets(lengths)

    for pair_index in prange(left_peak_indices.size):  # pylint: disable=not-an-iterable
        left_peak_index = int(left_peak_indices[pair_index])
        right_peak_index = int(right_peak_indices[pair_index])

        batch_count = 0
        batch_mean_left = 0.0
        batch_mean_right = 0.0
        batch_m2_left = 0.0
        batch_m2_right = 0.0
        batch_comoment = 0.0

        for spectrum_index in range(lengths.size):
            left_value = 0.0
            right_value = 0.0
            spectrum_length = lengths[spectrum_index]
            spectrum_offset = offsets[spectrum_index]

            if left_peak_index < spectrum_length:
                left_value = intensity_flat[spectrum_offset + left_peak_index]
            if right_peak_index < spectrum_length:
                right_value = intensity_flat[spectrum_offset + right_peak_index]

            batch_count += 1
            delta_left = left_value - batch_mean_left
            batch_mean_left += delta_left / batch_count
            delta_right = right_value - batch_mean_right
            batch_mean_right += delta_right / batch_count
            batch_m2_left += delta_left * (left_value - batch_mean_left)
            batch_m2_right += delta_right * (right_value - batch_mean_right)
            batch_comoment += delta_left * (right_value - batch_mean_right)

        if batch_count == 0:
            continue

        previous_count = int(counts[pair_index])
        if previous_count == 0:
            counts[pair_index] = batch_count
            mean_left[pair_index] = batch_mean_left
            mean_right[pair_index] = batch_mean_right
            m2_left[pair_index] = batch_m2_left
            m2_right[pair_index] = batch_m2_right
            comoment[pair_index] = batch_comoment
            continue

        total_count = previous_count + batch_count
        delta_left = batch_mean_left - mean_left[pair_index]
        delta_right = batch_mean_right - mean_right[pair_index]
        merge_weight = float(previous_count) * float(batch_count) / float(total_count)

        comoment[pair_index] += batch_comoment + delta_left * delta_right * merge_weight
        m2_left[pair_index] += batch_m2_left + delta_left * delta_left * merge_weight
        m2_right[pair_index] += (
            batch_m2_right + delta_right * delta_right * merge_weight
        )
        mean_left[pair_index] += delta_left * float(batch_count) / float(total_count)
        mean_right[pair_index] += delta_right * float(batch_count) / float(total_count)
        counts[pair_index] = total_count
