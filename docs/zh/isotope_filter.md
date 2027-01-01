# 同位素峰过滤

本文介绍 MassFlow 中的同位素峰过滤模块。



作者：董乐强 , 董京伟 

**问题反馈：** 如果在使用 MassFlow 或阅读文档时发现问题，可通过 [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues) 提交反馈，或联系邮箱：707244007@qq.com。

## 概述

同一种化合物由于天然同位素的存在，常会在质谱中出现一组相邻峰，同位素峰过滤用于在峰提取之后识别同一同位素簇中的后续同位素峰，并只保留最低 *m/z* 的起始峰以及未被分配到同位素簇的峰。

- 输入必须是已处理且已质心化的数据：每条谱具有自己的峰 *m/z* 数组。
- 程序会分别检查每个像素中的质谱，不会把不同像素的峰混在一起判断。
- 在预处理流程中调用时，后续同位素峰会从数据中删除；单独调用辅助函数时，默认只给出报告，设置 `remove=True` 才会删除。
- 推荐使用顺序为峰提取→同位素峰过滤→峰对齐 `peak_pick → filter_peaks_by_isotopes → peak_align`。

## 功能说明

### Preprocessor.filter_peaks_by_isotopes

```python
massflow.preprocess.api.PreprocessorAPI.filter_peaks_by_isotopes(
    *,
    mz_tolerance: float = 1.0,
    units: Literal["da", "ppm"] = "ppm",
    min_charge: int = 1,
    max_charge: int = 3,
    min_isotope_count: int = 3,
    max_isotope_count: int = 10,
    use_decreasing_model: bool = True,
    start_intensity_check: int = 2,
) -> Self
```

- 功能：在每条已质心化谱中识别同位素簇，删除簇内除最低 *m/z* 起始峰以外的峰，并写出过滤后的数据。如需得到被删除峰的报告，见 [CSV 报告](#csv-报告)。
- 参数：
  - `mz_tolerance`：同位素峰匹配容差，默认 `1.0`。输入值必须为有限正数。请根据仪器的质量精度选择；质量误差较大的数据（例如 TOF 数据）需要更大的值。早期版本默认 `10.0`，删除的峰更多。
  - `units`：容差单位，`"ppm"` 或 `"da"`，默认 `"ppm"`。`ppm` 容差不能超过 `100 ppm`，`da` 容差不能超过 `0.1 Da`。
  - 默认 `mz_tolerance=1.0` 是与默认 `units="ppm"` 配套的。如果将单位改为 `"da"`，必须同时将 `mz_tolerance` 改为适合 Da 单位的值。
  - `min_charge`、`max_charge`：搜索的电荷范围。搜索顺序从 `max_charge` 递减到 `min_charge`。电荷范围必须满足 `1 <= min_charge <= max_charge`。
  - `min_isotope_count`：一个候选簇被接受所需的最少峰数，包含起始峰。
  - `max_isotope_count`：一个候选簇最多检查的峰数，包含起始峰。
  - 同位素峰数必须满足 `2 <= min_isotope_count <= max_isotope_count`。
  - `use_decreasing_model`：是否启用后续同位素峰强度递减约束。当 `use_decreasing_model=False` 时，不执行同位素强度递减检查，此时 `start_intensity_check` 不再影响结果。
  - `start_intensity_check`：从第几个同位素索引开始检查强度递减，默认 `2`。输入值必须为非负整数值。

示例：

```python
from massflow.data_manager import MSDataManagerImzML
from massflow.preprocess import Preprocessor

dm = MSDataManagerImzML(filepath="data/example.imzML")
dm.load_head_data()

filtered = (
    Preprocessor(
        dm,
        batch_size=512,
        output_path="data/isotope_filtered.imzML",
    )
    .peak_pick(method="mad", snr=2.0)
    .filter_peaks_by_isotopes(
        mz_tolerance=1.0,
        units="ppm",
        min_charge=1,
        max_charge=3,
        min_isotope_count=3,
    )
    .start()
)

filtered.close()
dm.close()
```

该示例依次完成：

1. 读取 imzML 数据；
2. 将轮廓谱提取为逐谱质心峰列表；
3. 在 1～3 价电荷范围内寻找同位素组；
4. 保留每组起始峰并删除后续峰；
5. 保存过滤后的峰列表。

![2b7477af770d5f32a8d007f8edbc4610](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/2b7477af770d5f32a8d007f8edbc4610.jpg_view)



### 流程图

```mermaid
  graph TD
 A["峰提取后的单条谱图"] --> B["选择一个未分配峰"]
  B --> C["按电荷计算理论同位素位置"]
  C --> D["检查误差和峰组长度"]
  D --> E["采用第一个满足条件的电荷组"]
  E --> F["保留单同位素峰和未分配峰"]
```

## CSV 报告

辅助函数 `filter_peaks_by_isotopes` 可以写出拟移除峰的报告，默认不改动数据：

```python
from massflow.data_manager import MSDataManagerImzML
from massflow.preprocess.helper.isotope_filter_helper import filter_peaks_by_isotopes

# 已完成峰提取、尚未峰对齐的数据
dm = MSDataManagerImzML(filepath="data/centroided.imzML")
dm.load_head_data()

filter_peaks_by_isotopes(
    data_manager=dm,
    mz_tolerance=1.0,
    max_charge=3,
    batch_size=512,
    report_path="reports/isotopes.csv",
)
dm.close()
```

程序按 `batch_size` 分批读取谱图并写入报告。`report_path` 没有后缀时自动添加 `.csv`；为 `None`（默认）时不写报告。

设置 `remove=True` 时，还会删除这些峰，并返回新的数据管理器，使用完后需要关闭：

```python
with MSDataManagerImzML(filepath="data/centroided.imzML") as dm:
    dm.load_head_data()
    filtered_dm = filter_peaks_by_isotopes(
        data_manager=dm,
        mz_tolerance=1.0,
        max_charge=3,
        remove=True,
        output_path="data/isotope_filtered.imzML",
        report_path="reports/isotopes.csv",
    )
    filtered_dm.close()
```

不设置 `output_path` 时，结果写入 `temp_dir` 中的临时文件，关闭返回的数据管理器后即被删除。输入的数据管理器仍可继续使用。

该函数也可以直接处理一批数据的数组：`filter_peaks_by_isotopes(mz_data, intensity, lengths, ...)` 返回三个数组，设置 `remove=True` 时返回过滤后的结果。

报告中的每一行对应一个拟移除的同位素峰，包含四列：

| spectrum_index | representative_mz | isotope_mz | charge |
|---|---|---|---|
| 0 | 500.000000 | 501.003355 | 1 |
| 0 | 500.000000 | 502.006710 | 1 |

`spectrum_index` 是谱图在输入中的位置，从 0 开始；`representative_mz` 是该同位素簇的起始峰，也就是过滤时保留的峰；`charge` 是识别出的电荷数。没有匹配时，报告只有表头。

## 算法说明

当前实现使用固定的碳同位素质量差：

```text
ISOTOPE_MASS_DIFFERENCE = 1.003354838 Da
```

对于起始峰 `M` 和电荷 `z`，第 `k` 个候选同位素峰位置为：

$$
(m/z)_{\mathrm{expected}}
=
M
+
\frac{k \times 1.003354838}{z}
$$

逐谱处理过程如下：

1. 从最低 *m/z* 的未分配峰开始。
2. 按 `max_charge → min_charge` 的顺序测试电荷状态。
3. 对每个期望 *m/z*，在容差窗口内选择误差最小的峰。
4. 遇到缺失峰、已分配峰或不满足强度模型时停止扩展。
5. 若簇大小达到 `min_isotope_count`，保留起始峰，并把其余同位素峰标记为拟移除。
6. 未组成有效同位素簇的峰保持不变。

### 强度递减模型

默认 `start_intensity_check=2` 不检查 M+1 是否低于起始峰，而是从 M+2 开始逐项比较：当前候选峰不能高于前一个已找到峰。若真实同位素分布不符合这一简化条件，算法可能不确认该组。若把 `start_intensity_check` 设置为大于或等于 `max_isotope_count`，循环中不会到达强度检查起点，相当于虽然保留 `use_decreasing_model=True`，实际却没有执行递减检查；当前入口不会阻止这种组合。

## 使用注意事项

- 不要在 `peak_align` 之后调用本算法。共享 *m/z* 轴会被识别为连续型数据，流程会以 `RuntimeError` 结束，其起因是 `ValueError`（Isotope filtering requires processed + centroided m/z data.）。
- 该实现只依据同位素质量间距和可选强度趋势判断，不使用分子式、理论同位素丰度或空间相关性。
- 较大的 `max_charge` 和 `max_isotope_count` 会增加每个起始峰的搜索工作量。
- 容差过宽可能把邻近非同位素峰并入簇；容差过窄可能漏掉真实同位素峰。

## 参考

- [`preprocess/helper/isotope_filter_helper.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/helper/isotope_filter_helper.py)：输入校验与数组压缩入口
- [`preprocess/numba/isotope_filter_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/isotope_filter_numba.py)：逐谱保留掩码和 Numba 并行实现
- [`preprocess/flat_pre_fun.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/flat_pre_fun.py)：`FlatPreprocess.isotope_filter_flat`：扁平数据组预处理入口
- [`preprocess/api.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/api.py)：`PreprocessorAPI.filter_peaks_by_isotopes`:同位素过滤功能调用入口
- [`preprocess/pipeline/planner.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/pipeline/planner.py)：峰提取、同位素过滤、参考轴构建与峰对齐的执行顺序
