# 基线校正

本文介绍 MassFlow 中的基线校正模块。



作者：董乐强 , 董京伟 

**问题反馈：** 如果在使用 MassFlow 或阅读文档时发现问题，可通过 [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues) 提交反馈，或联系邮箱：707244007@qq.com。

## 概述

质谱中的基线是随 *m/z* 缓慢变化的背景信号。基线过高时，可能影响峰强度比较、归一化和峰提取。

基线校正会先估计背景曲线，再从原始强度中扣除该背景，使真实峰更容易与背景区分。MassFlow 会把扣除后小于 0 的强度设为 0，并保持 *m/z* 和空间坐标不变。

- 输入与输出
  - 输入为待处理的质谱数据。使用者只需要提供数据文件路径，MassFlow 会自动读取每个像素的 m/z 和信号强度。
  - 输出为基线校正后的质谱数据，处理前后的 *m/z* 位置和像素坐标保持不变，强度为校正后的结果。

- 方法：

  - LocMin（`locmin_numba`）：根据谱图中局部较低的信号位置估计背景变化趋势，适合常规基线校正。

  - SNIP（`snip_numba`）：通过多次迭代逐步估计背景，通常更适合峰较密集、背景变化较明显的数据，并能较好地保留峰形。

## 使用前先判断是否需要基线校正

基线校正不是所有数据都必须执行的步骤。

处理前应先查看原始轮廓质谱：

- 如果峰间背景已经接近稳定水平，没有明显整体抬升或缓慢漂移，通常不需要做基线校正；
- 如果峰间背景明显高于零点附近，并随 *m/z* 呈缓慢变化趋势，再考虑使用基线校正。


## 功能说明

### Preprocessor.baseline_correction

```python
massflow.preprocess.api.PreprocessorAPI.baseline_correction(
    *,
    method: str = "locmin_numba",
    smooth: str = "none",
    span: float = 0.1,
    upper: bool = False,
    width: int = 5,
    niter: int = 15,
    baseline_scale: float = 1.0,
    m: int | None = None,
    decreasing: bool = True,
    backend: Literal["python", "cardinal"] = "python",
) -> Self
```

- 功能：按批次对所有质谱执行基线校正。
- 参数：
  - `method`：基线校正方法，默认 `"locmin_numba"`。可选方法为`"locmin_numba"`和`"snip_numba"`
    - `"locmin_numba"`：根据局部低点建立基线锚点，参数较直观，适合先作为常规基线校正方法尝试；
    - `"snip_numba"`：通过迭代逐步估计背景，在峰较密集或背景形态较复杂时可以作为另一种选择。
  - `baseline_scale`：基线缩放因子，取值 `(0, 1]`，默认 1.0。值越小越不容易过度扣除；`1.0` 表示扣除完整基线。
  - 选择LocMin Numba方法需要调整的参数：
    - `smooth`：LocMin 平滑方式，`"none"` 用直线连接各局部最低点；`"loess"` 在此基础上再用局部直线拟合对曲线做平滑。默认 `"none"`。
    - `span`：Loess 平滑跨度比例（0 < span ≤ 1），默认 0.1。值越大越平滑。该参数只有在 `smooth="loess"` 时生效。
    - `upper`：`True` 时使用局部最大值作为锚点（上包络），默认 `False`。为上包络时设为 `True`；基线一般保持 `False`。
    - `width`：局部极值检测的邻域宽度，默认 5。窗口越大，锚点越稀疏；建议从 5–9 开始。必须为整数且 `>= 3`。
    - `niter`：loess 平滑的附加拟合轮数，为不小于 0 的整数，默认 15。每一轮都会降低偏离上一轮曲线较远的点的权重；取 `0` 时只拟合一次。该参数只有在 `smooth="loess"` 时生效。
  - 选择SNIP Numba方法需要调整的参数
    - `m`：SNIP 窗口半宽，以数据点计，至少为 1；为 `None`（默认）时取 100，且不超过谱图长度的一半；窗口过大可能导致过度扣除。
    - `decreasing`：SNIP 迭代方向，`True` 为从大到小。`True`（粗到细）通常更稳健；`False`（细到粗）更强调局部优先。
  - `backend`：后端方法，`"python"`（默认）或 `"cardinal"`。Cardinal 后端需要先配置 [R 环境](./r_environment_setup.md)，并有三点区别：`niter`、`baseline_scale` 和 `m` 不生效（修改时会记录警告）；SNIP 的窗口取自 `width`；LocMin 不使用 `width`。
  

示例：

```python
from massflow.data_manager import MSDataManagerImzML
from massflow.preprocess import Preprocessor
from massflow.tools.plot import plot_spectrum
from massflow.tools.imzml_monkey_patch import risky_imzml_loader

with risky_imzml_loader():
    dm = MSDataManagerImzML(filepath="data/example.imzML")
    dm.load_head_data()

corrected = (
    Preprocessor(dm)
    .baseline_correction(method="locmin_numba", width=5, baseline_scale=1)
    .start()
)

plot_spectrum(
    base=dm.ms[0],
    target=corrected.ms[0],
    mz_range=(120.0, 300.0),
    intensity_range=(0.0, 50),
    metrics_box=False,
)

corrected.close()
dm.close()
```

该示例依次完成：

1. 读取 imzML 数据；
2. 使用 LocMin 方法估计每条谱图的基线；
3. 从原始强度中扣除基线；
4. 将扣除后小于 0 的强度设为 0； 
5. 显示处理前后的谱图对比；

输出结果展示（小鼠肾脏的 MALDI 实测谱图，叠加了模拟的背景）：

`"locmin_numba"`方法：

![baseline_locmin](https://neonexus-picture.oss-ap-southeast-1.aliyuncs.com/test/20270101003517872.jpg/kawu_tech_ez)

`"snip_numba"`方法：

![baseline_snip](https://neonexus-picture.oss-ap-southeast-1.aliyuncs.com/test/20270101003446740.jpg/kawu_tech_ez)

## 总体处理流程图

```mermaid
graph TD
  A["输入原始谱图"] --> B["选择 locmin_numba 或 snip_numba"]
  B --> C["估计背景基线"]
  C --> D["按 baseline_scale 调整扣除比例"]
  D --> E["原始强度减去估计基线"]
  E --> F["将负强度设为 0"]
  F --> G["输出校正后数据"]
```

## 错误处理与日志

- 输入数据必须为非空一维 numpy 数组，否则抛出 `TypeError` / `ValueError`。
- 基线缩放的`baseline_scale` 必须为有限数且在 `(0,1]`；否则抛出 `ValueError`。
- 方法仅支持 `"locmin_numba"` 和 `"snip_numba"`，输入其他方法会抛出 `ValueError`。
- LocMin 要求 `width >= 3`，且 `smooth` 为 `"none"` 或 `"loess"`；使用 `"loess"` 时，`span` 须在 `(0, 1]` 内，`niter` 须为不小于 0 的整数。SNIP 要求 `m >= 1`。不满足时抛出 `ValueError`。
- 通过 `Preprocessor` 运行该步骤时，上述错误会使流程以 `RuntimeError: Async preprocessing pipeline failed.` 结束，原始错误会作为起因显示在报错信息中。

## 参考

- [`preprocess/helper/baseline_correction_helper.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/helper/baseline_correction_helper.py)：基线校正分发器（baseline_corrector）
- [`preprocess/numba/baseline_correction_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/baseline_correction_numba.py)：Numba 加速实现（baseline_locmin_numba、baseline_snip_numba）
- [`preprocess/numba/extrema_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/extrema_numba.py)：局部极值、突出度与峰边界内核
- [`preprocess/numba/loess_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/loess_numba.py)：loess 平滑（loess_jit），方法见 W. S. Cleveland, *Robust Locally Weighted Regression and Smoothing Scatterplots*, Journal of the American Statistical Association 74 (1979), 829–836
- [`preprocess/flat_pre_fun.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/flat_pre_fun.py)：`FlatPreprocess.baseline_correction_flat`：扁平数据组预处理入口
- [`preprocess/api.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/api.py)：`PreprocessorAPI.baseline_correction`：基线校正功能的调用入口
