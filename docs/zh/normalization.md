# 归一化

本文介绍 MassFlow 中的归一化模块。



作者：董乐强，董京伟

**问题反馈：** 如果在使用 MassFlow 或阅读文档时发现问题，可通过 [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues) 提交反馈，或联系邮箱：707244007@qq.com。

## 概述

不同像素的整体信号强度可能受到组织厚度、取样量、离子化效率和仪器响应变化影响。强度归一化用于把每条谱图调整到可比较的尺度，减少“整条谱图整体偏强或偏弱”对离子图和后续统计分析的影响。

- 输入与输出
  - 输入为待处理的质谱数据。使用者只需要提供数据文件路径，MassFlow 会自动读取每个像素的 *m/z* 和信号强度。
  - 输出为归一化后的质谱数据，处理前后的 *m/z* 位置和像素坐标保持不变，强度替换为归一化后的值。
- 方法
  - TIC（Total Ion Current）归一化（`tic_numba`）：将每条谱的强度缩放使总和（sum）等于指定值。
  - RMS（Root Mean Square）归一化（`rms_numba`）：将每条谱的强度缩放使均方根（RMS）等于指定值。
  - 参考峰归一化（`ref_numba`）：将每条谱的强度缩放使指定 m/z 附近的信号归一化到目标值。

## 功能说明

### Preprocessor.normalization

```python
massflow.preprocess.api.PreprocessorAPI.normalization(
    *,
    method: str = "tic_numba",
    scale: float | None = None,
    ref: float | None = None,
    ref_tolerance: float = 0.1,
    backend: Literal["python", "cardinal"] = "python",
) -> Self
```

- 功能：按批次对所有质谱执行归一化。

- 参数：

  - `method`：归一化方法，默认 `"tic_numba"`。有三种方法可供选择：`"tic_numba"`、`"rms_numba"`、`"ref_numba"`。

    - `"tic_numba"`：根据每条质谱的总离子流进行归一化。适合希望减小不同像素整体总信号量差异的情况。
    - `"rms_numba"`：根据每条质谱的均方根强度进行归一化。由于强度在计算 RMS 时会被平方，高强度信号对归一化因子的影响相对更大
    - `"ref_numba"`：根据指定参考峰进行归一化。当实验中存在已知内标峰或其他明确且稳定的参考信号时使用。

  - `scale`：归一化的目标值（可选），必须为有限非负数。归一化后，总强度（TIC）、均方根强度（RMS）或参考峰强度等于该值。为 `None`（默认）时，Python 后端的 TIC 和 RMS 取每条谱图的点数，参考峰取 1。例如 TIC 归一化时设为 1000 或 10000，便于数值展示。

  - `ref`：目标内标峰 *m/z* 值，使用 `method="ref_numba"` 时建议显式提供。未填写时，程序取当前批次 *m/z* 数据中间位置的值作为临时参考值，不同批次可能不同。Cardinal 后端必须提供 `ref`。

  - `ref_tolerance`：参考峰匹配容差（Python 后端的 `ref_numba` 方法使用），默认 0.1Da。例如 `ref=500`、`ref_tolerance=0.1` 可理解为在 `500 ± 0.1 Da` 的邻域内寻找参考信号。输入值必须为有限的非负数。

  - `backend`：`"python"`（默认）或 `"cardinal"`。下述容差匹配及失败时保留原值的行为适用于 Python 后端；Cardinal 使用自身参考匹配规则，非默认 `ref_tolerance` 会被告警并忽略；使用前需先配置 [R 环境](./r_environment_setup.md)。

示例：

```python
from massflow.data_manager import MSDataManagerImzML
from massflow.preprocess.preprocessor import Preprocessor
from massflow.tools.plot import plot_spectrum

FILE_PATH = "data/example.imzML"
dm = MSDataManagerImzML(filepath=FILE_PATH)
dm.load_head_data()

normalized = (
    Preprocessor(dm)
    .noise_reduction(method="gaussian_numba", window=7)
    .normalization(method="tic_numba")
    .start()
)

plot_spectrum(
    base=dm.ms[100],
    target=normalized.ms[100],
    mz_range=(400.0, 420.0),
    metrics_box=True,
)
normalized.close()
dm.close()
```

该示例依次完成：

1. 读取 imzML 数据；
2. 对每条谱图做高斯平滑；
3. 计算平滑后每条谱图的总离子流；
4. 用同一比例缩放每条谱图中的所有信号强度，使总强度等于该谱图的点数（`scale` 的默认值）。

![image-20260430140609289](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/image-20260430140609289.jpg_view)



### 总体工作流程图

```mermaid
graph TD
  A["输入每条谱图的强度"] --> B["选择 TIC、RMS 或参考峰"]
  B --> C["计算当前谱图的归一化基准"]
  C --> D["确定目标 scale"]
  D --> E["用同一比例缩放整条谱图"]
  E --> F["保持 m/z 和空间坐标不变"]
  F --> G["输出归一化数据"]
```



## 方法详解

### TIC 归一化（tic_numba）

根据每条谱图中所有信号强度的总和对整条谱图进行统一缩放。归一化后，一条谱图中所有信号强度之和等于 `scale`；默认取该谱图的点数，此时平均强度为 1。

适用场景：它适合用于减小不同像素之间总信号量差异，使不同像素的谱图更方便进行比较。

### RMS 归一化（rms_numba）

根据整条谱图的均方根强度$RMS=\sqrt{\frac{1}{n}\sum_{i=1}^{n}x_i^2}$，对所有峰进行统一缩放。归一化后，谱图的 RMS 等于 `scale`，默认取该谱图的点数。

由于强度在计算过程中会被平方，高强度信号对 RMS 的贡献相对更大。因此，RMS 归一化与 TIC 归一化对不同强度分布的质谱可能产生不同的缩放结果

### 参考峰归一化（ref_numba）

以下匹配和告警规则针对 Python 后端。

参考峰归一化使用一个预先选定的离子峰作为参照，将每条谱图中的其他峰按该参考峰的强度进行缩放。如果设置了 `scale`，归一化结果会再乘以 `scale`。

建议通过 `ref` 显式指定内标或其他稳定参考离子，并用 `ref_tolerance` 设置 Da 容差；不要依赖未填写 `ref` 时程序按批次选取的临时参考值。程序在容差内选择最近的 m/z 点作为强度基准。没有匹配点，或匹配强度非正、为 NaN 时，该条谱保留原始强度，不再应用 `scale`，并汇总告警受影响谱数。



以下为三种归一化方法处理之后产生的离子图：

TIC 归一化（tic_numba）：

![ion_500_2000_2](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260815221630080.jpg_view)

RMS 归一化（rms_numba）：

![ion_500_2000_1](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260815221602925.jpg_view)

参考峰归一化（ref_numba） 选择`ref`=500作为参考值：

![ion_500_2000_3](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260815221707408.jpg_view)

## 错误处理与日志

- 输入校验：输入数据必须为 numpy 数组，否则抛出 `TypeError`；数组为空或不是一维时抛出 `ValueError`。

- method 校验：仅支持 `"tic_numba"`、`"rms_numba"`、`"ref_numba"`，否则抛出 `ValueError`。

- `scale` 和 `ref_tolerance` 校验：必须为有限非负数，否则抛出 `ValueError`。

- 通过 `Preprocessor` 运行该步骤时，上述错误会使流程以 `RuntimeError: Async preprocessing pipeline failed.` 结束，原始错误会作为起因显示在报错信息中。

- 使用 TIC 或 RMS 归一化时，如果某条谱的总离子流或均方根不为正，或为 NaN，该谱的强度全部置 0。

- 使用 `"ref_numba"` 时，应检查 `ref` 是否位于当前数据的 *m/z* 范围内；无匹配或匹配强度非正、为 NaN 的谱保留原值，并汇总告警。

  

## 参考

- [`preprocess/helper/normalizer_helper.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/helper/normalizer_helper.py)：归一化分发器（normalizer）

- [`preprocess/numba/normalization_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/normalization_numba.py)：Numba 加速实现（normalizer_numba）

- [`preprocess/flat_pre_fun.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/flat_pre_fun.py)：`FlatPreprocess.normalization_flat`：扁平预处理入口

- [`preprocess/api.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/api.py)：`PreprocessorAPI.normalization`：归一化功能的调用入口

