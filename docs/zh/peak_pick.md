# 峰提取

本文介绍 MassFlow 中的峰提取模块。



作者：董乐强，董京伟

**问题反馈：** 如果在使用 MassFlow 或阅读文档时发现问题，可通过 [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues) 提交反馈，或联系邮箱：707244007@qq.com。

## 概述

轮廓质谱通常包含大量连续的 *m/z* 采样点，其中很多数据点位于峰与峰之间，并不代表独立的离子峰。 峰提取用于从连续谱线中识别可能的离子峰位置，并结合信号强度和噪声水平去除不明显的候选峰。

处理后，每条谱图会由连续谱线转换为较稀疏的峰列表，只保留识别出的峰位置及其对应强度。 MassFlow 在峰提取过程中会检查局部峰顶、信噪比和峰的突出程度，并可根据峰形确定峰的范围。

峰提取不会改变像素的空间位置，但会明显减少每条谱图中的 *m/z* 数据点数量，为后续同位素过滤、峰对齐和统计分析提供更简洁的数据。

- 输入与输出
  - 输入为待处理的质谱数据。使用者只需要提供数据文件路径，MassFlow 会自动读取每个像素的 *m/z* 和信号强度。
  - 输出为峰提取后的质谱数据，只保留识别出的峰位置及其对应强度，非峰数据点被移除。
- 峰检测策略
  - 局部极大值检测： 通过固定窗口 `width` 检查谱图中的局部高点，寻找可能的峰位置。
  - 信噪比过滤：根据估计的噪声水平，去除信噪比低于 `snr` 的候选峰。
  - 候选峰筛选（可选）：`prominence` 和 `relheight` 用于筛选候选峰；`return_type="area"` 时另行搜索积分边界。

## 功能说明

### Preprocessor.peak_pick

```python
massflow.preprocess.api.PreprocessorAPI.peak_pick(
    *,
    width: int = 5,
    method: str = "mad",
    snr: float = 2.0,
    return_type: str = "height",
    prominence: float | None = None,
    relheight: float | None = None,
    nbins: int = 1,
    overlap: float = 0.5,
    backend: Literal["python", "cardinal"] = "python",
) -> Self
```

- 功能：在每条谱图中提取峰，将每条轮廓谱转换为只保留峰顶的质心峰列表。
- 参数：
  - `width`：局部极大值检测的窗口大小参数，默认 5。半径为 `width // 2`，实际窗口包含 `2 * (width // 2) + 1` 个点，默认即 5 点；Python 后端要求候选点两侧窗口完整。决定局部极大值检测的邻域范围。较大的 width 合并邻近小峰，较小的 width 保留更多峰。`width` 小于 2 时不会检出任何峰。建议范围：3–11。根据仪器分辨率和期望峰密度调节。
  - `method`：噪声估计方法，`"sd" | "mad" | "quantile" | "diff"`，默认 `"mad"`。
    - `mad`、`sd` 和 `quantile` 会先用 9 点高斯滤波平滑谱图，再以原谱与平滑曲线之差的绝对值作为噪声样本。
    - `mad`：取这些差值的中位数绝对偏差，再乘以 1.4826。少量大峰对它影响很小。
    - `sd`：取这些差值的标准差，适用于噪声分布比较均匀的情况。大峰会抬高估计值，此时 `"mad"` 更稳健。
    - `quantile`：取这些差值的 95% 分位数。估计值通常高于 `"mad"`，因此保留的弱峰更少。
    - `diff`：不做平滑，取各点强度与相邻点平均差分之间的平均距离。平均差分通常接近 0，因此估计值接近谱图的平均强度。
  - `snr`：信噪比阈值，默认 2.0。 `snr × noise` 为最小峰值，峰值低于此阈值的候选峰被丢弃。建议范围：1.5–5.0。较低的 snr 保留更多弱峰（含噪），较高的 snr 更保守。
  - `return_type`：峰强度返回类型，`"height"`（峰顶高度）或 `"area"`（峰面积），默认 `"height"`。
    - `"height"`：使用峰顶位置的信号强度作为该峰的强度。计算简单，适合常规峰提取、峰对齐和后续峰过滤，也是第一次使用时的推荐选择；
    - `"area"`：使用峰边界范围内的积分面积表示峰强度。适合分析中明确希望利用完整峰形信息的情况，Python 后端沿峰顶两侧下降搜索局部低点作为积分边界，`relheight` 不控制积分边界。
  - `prominence`：峰顶高出两侧谷底中较高一侧的最小高度，单位与数据强度相同（可选）。突出度低于该值的峰会被丢弃，数值越大，筛选越严格。
  - `relheight`：相对于 prominence 筛选后最高候选峰的最小峰高比例（可选，仅 Python 后端）。低于该比例的候选峰会被丢弃，对 `"height"` 和 `"area"` 都生效，不控制积分边界；Cardinal 后端会告警并忽略该参数。
  - `nbins`：噪声估计的分箱数，默认 1（每条谱使用一个噪声估计值），必须 `>= 1`。多箱估计会插值得到噪声曲线，不会把峰检测拆成独立数据块。
  - `overlap`：噪声估计分箱的重叠比例，默认 0.5，在 `nbins > 1` 时影响噪声曲线；不是独立峰检测块之间的重叠。
  - `backend`：后端方法，`"python"`（默认）或 `"cardinal"`。Cardinal 后端需要先配置 [R 环境](./r_environment_setup.md)。

示例：

```python
from massflow.data_manager import MSDataManagerImzML
from massflow.preprocess.preprocessor import Preprocessor
from massflow.tools.plot import plot_spectrum

FILE_PATH = "data/example.imzML"
dm = MSDataManagerImzML(filepath=FILE_PATH)
dm.load_head_data()

# 链式调用：先降噪，再峰提取
processed = (
    Preprocessor(dm)
    .noise_reduction(method="gaussian_numba", window=7)
    .peak_pick(method="quantile", snr=3.0, width=5)
    .start()
)

plot_spectrum(
    base=dm.ms[0],
    target=processed.ms[0],
    mz_range=(400, 410),
    intensity_range=(0.0, 20),
    plot_mode=["line", "stem"],
    metrics_box=True,
)

processed.close()
dm.close()
```

该示例依次完成：

1. 读取 imzML 数据；
2. 进行高斯平滑；
3. 进行峰提取



以下为使用同一数据集、设置不同 `method` 所得到的结果：

`method=sd` 

![image-20260906171641959](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260906171642067.jpg_view)

`method=mad` 

![image-20260906172246817](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260906172246913.jpg_view)

`method=quantile` 

![Snipaste_2026-08-11_20-45-03](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/Snipaste_2026-08-11_20-45-03.jpg_view)

`method=diff` 

![image-20260906171459963](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260906171500063.jpg_view)



## 总体流程图

```mermaid
graph TD
  A["经过基础预处理的谱图"] --> B["寻找局部峰顶"]
  B --> C["估计噪声水平"]
  C --> D["按 SNR 等条件筛选候选峰"]
  D --> E["计算峰高或峰面积"]
  E --> F["移除非峰数据点"]
  F --> G["输出质心谱数据"]
```



## 错误处理

- 无效输入可能抛出 `ValueError` 或 `TypeError`，是否记录日志取决于具体校验路径。
- method 校验：仅支持 `"sd"`, `"mad"`, `"quantile"`, `"diff"`，否则抛出 `ValueError`。
- snr 校验：必须为有限正值，否则不进行信噪比过滤。
- `width` 不做校验：小于 2 时不会报错，但不会检出任何峰。
- return_type 校验：仅支持 `"height"`、`"area"`，否则抛出 `ValueError`。
- nbins 和 overlap 校验：`nbins` 不小于 1，`overlap` 在 `[0.0, 0.99]` 范围内，否则抛出 `ValueError`。
- 通过 `Preprocessor` 运行该步骤时，上述错误会使流程以 `RuntimeError: Async preprocessing pipeline failed.` 结束，原始错误会作为起因显示在报错信息中。

## 参考

- [`preprocess/helper/peak_pick_helper.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/helper/peak_pick_helper.py)：峰提取核心实现（peak_picker）
- [`preprocess/helper/est_noise_helper.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/helper/est_noise_helper.py)：噪声估计函数（estimator）
- [`preprocess/numba/peak_pick_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/peak_pick_numba.py)：Numba 加速的局部极大值检测与滤波
- [`preprocess/numba/extrema_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/extrema_numba.py)：局部极值、突出度与峰边界内核
- [`preprocess/numba/est_noise_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/est_noise_numba.py)：Numba 加速的噪声估计
- [`preprocess/flat_pre_fun.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/flat_pre_fun.py)：`FlatPreprocess.peak_pick_flat`：扁平预处理入口
- [`preprocess/api.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/api.py)：`PreprocessorAPI.peak_pick`：峰提取功能的调用入口
