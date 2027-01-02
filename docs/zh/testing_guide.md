# 测试指南

MassFlow 项目致力于保持高质量的代码标准。为了确保功能的正确性和稳定性，我们使用 [pytest](https://docs.pytest.org/) 作为主要的单元测试框架。

本文档将指导你如何运行现有测试以及了解目前的测试覆盖范围。

看文档前，请参考视频：

https://www.bilibili.com/video/BV1KZWKz3Ek5/

然后参考官方文档网站：https://pytest.cn/en/stable/

仅参考下面部分即可：

![image-20251123232704789](https://s2.loli.net/2025/11/23/Scr9hJnUxEIQiDT.png)

## Pytest 简介

`pytest` 是一个成熟且功能强大的 Python 测试工具，它以其简洁的语法和强大的扩展性而闻名。

### 基本用法

在 MassFlow 项目中，所有的测试代码都位于 `tests/` 目录下。请先安装开发依赖：

```bash
uv sync --group dev
```

之后可以在项目根目录的终端中执行以下命令来运行测试。如果没有激活虚拟环境，请在每条命令前加上 `uv run`。

**运行所有测试：**

```bash
pytest
```

**运行特定文件的测试：**

```bash
pytest tests/test_read.py
```

**显示详细输出（包括通过的测试）：**

```bash
pytest -v
```

## 测试插件与配置

开发依赖组 `dev` 包含 `pytest` 和以下插件：

- **pytest-benchmark**：用于测试代码运行时间。
- **pytest-memray**：用于追踪代码内存消耗情况，不支持 Windows。
- **pytest-monitor**：把每个测试的运行时间和内存占用记录到 `.pymon` 文件中。可以用 `--no-monitor` 关闭，例如同时运行多组测试时。

用于生成代码覆盖率报告的 `pytest-cov` 不在该依赖组中，需要时请单独安装。

## 基本的测试流程

测试的目标主要聚焦于三个方面：

首先是运行时间，在基本的测试结果里面，我们需要借助插件完成高精度的时间测量，如：

```python
@pytest.mark.benchmark(timer=time.perf_counter)
```

benchmark 主要提供了一个代码运行时间的基准测试方法，包含多次运行测试，测试热身等操作，避免因为系统导致的时间不准确的问题。

![image-20251123232125843](https://s2.loli.net/2025/11/23/Dz4Fn1UqeHWI8kL.png)

其次是运行占用内存，使用 `pytest --memray` 可以激活插件，在运行的同时计算内存消耗。注意插件激活的时候，运行时间是不准确的，仅关注内存使用即可。

![image-20251123232751227](https://s2.loli.net/2025/11/23/DHk4Xa7KLiFhBAN.png)

最后是代码运行结果是否正确，代码运行是否正确的判断取决于代码的编写目的。比如降噪的代码，就要对比降噪后的信号和降噪前的 SNR 还有相似度，将这两个指标作为判断。这里不再赘述，每个代码有每个代码的测试要求，根据情况设计，基本方法包含：

- 量化指标测试
- 与按算法定义直接计算的简单参考实现对比

## 现有测试项目概览

| 内容 | `tests/` 中的文件 |
| --- | --- |
| 谱图读写 | `test_read.py`、`test_swap.py`、`test_ms_data_manager_zarr.py`、`test_export_imzml.py`、`test_meta_data.py`（元数据） |
| 谱图预处理 | `test_baseline.py`、`test_noise_reduction.py`、`test_normalization.py`、`test_est.py`（噪声估计） |
| 峰提取和峰对齐 | `test_peak_kernels.py`（也包含基线、噪声估计和归一化）、`test_peak_pick.py`、`test_peak_alignment.py` |
| 峰过滤 | `test_isotope_filter.py`、`test_adduct_filter.py`、`test_peak_filter.py`（统计过滤和同位素过滤） |
| 预处理流程 | `test_async_pipeline.py`、`test_numba_runtime.py`、`test_main_plot.py`（示例脚本 `main.py`） |
| 离子图 | `test_ion_image_binary.py`、`test_ion_image_h5.py`、`test_ion_image_zarr.py`、`test_ion_image_dataloader_benchmark.py`、`test_plot_ion_image.py` |
| UMAP 和 KMeans | `test_umap_kmeans.py` |
| 工具函数 | `test_tools.py` |
| 智能体技能 | `test_agent_skills.py` 检查技能文档提到的工具和参数在 mzorbit 中是否存在，没有安装 mzorbit 时跳过。`agent_evals/` 评估一条请求会加载哪个技能，需要手动运行 |

### 不需要示例数据的测试

以下文件会自己生成小数据，任何环境下都可以运行：

```bash
pytest tests/test_peak_kernels.py tests/test_isotope_filter.py tests/test_adduct_filter.py
pytest tests/test_ms_data_manager_zarr.py tests/test_numba_runtime.py tests/test_main_plot.py
pytest tests/test_meta_data.py tests/test_agent_skills.py
```

mzorbit 的测试同样不需要示例数据。先用 `uv sync --all-packages --extra mcp` 安装两个包，再运行 `pytest mzorbit/tests`。

### 需要示例数据的测试

其余测试从 `data/` 文件夹读取真实数据，该文件夹不在仓库中。多数测试使用 `data/example.imzML`（以及 `data/example.ibd`），部分测试使用其他文件名，这些名称定义在测试文件的开头，例如峰提取后的数据 `data/picked.imzML`。缺少文件时，多数测试会被跳过，少数会失败。

在 macOS 和 Linux 上，`test_read.py` 中的读取性能测试会运行 `sudo purge` 清除磁盘缓存，因此终端可能会要求输入密码。`purge` 命令只存在于 macOS。

以下环境变量为可选项：

| 变量 | 作用 |
| --- | --- |
| `MASSFLOW_EXAMPLE_IMZML` | `test_ion_image_zarr.py` 使用的数据路径 |
| `MASSFLOW_BENCH_ROUNDS` | `test_ion_image_zarr.py` 中性能测试的轮数，默认为 `1` |
| `MASSFLOW_PURGE_PASSWORD` | 设置后，离子图性能测试会在读取前用 `sudo purge` 清除 macOS 的磁盘缓存，并把该密码传给 `sudo` |

## 贡献测试

我们强烈建议在提交新功能或修复 Bug 时包含相应的测试用例。

1. 新测试文件应放置在 `tests/` 目录下。
2. 文件名必须以 `test_` 开头，例如 `test_noise_reduction.py`。
3. 尽量使用测试自己生成的小数据，使测试在任何环境下都能运行。
