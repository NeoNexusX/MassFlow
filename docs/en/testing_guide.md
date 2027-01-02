# Testing Guide

The MassFlow project is committed to maintaining high code quality standards. To ensure the correctness and stability of functionality, we use [pytest](https://docs.pytest.org/) as our primary unit testing framework.

This document will guide you on how to run existing tests and understand the current test coverage.

Before reading, you can refer to this video (Chinese):

https://www.bilibili.com/video/BV1KZWKz3Ek5/

Then refer to the official documentation website: https://docs.pytest.org/en/stable/

## Introduction to Pytest

`pytest` is a mature and powerful Python testing tool known for its simple syntax and strong extensibility.

### Basic Usage

In the MassFlow project, all test code is located in the `tests/` directory. Install the development dependencies first:

```bash
uv sync --group dev
```

You can then run tests by executing the following commands in the terminal at the project root. If the virtual environment is not activated, put `uv run` in front of each command.

**Run all tests:**

```bash
pytest
```

**Run tests for a specific file:**

```bash
pytest tests/test_read.py
```

**Show detailed output (including passed tests):**

```bash
pytest -v
```

## Test Plugins and Configuration

The `dev` dependency group contains `pytest` and the following plugins:

- **pytest-benchmark**: Used to test code execution time.
- **pytest-memray**: Used to track code memory consumption. It is not available on Windows.
- **pytest-monitor**: Records the running time and memory use of every test in the file `.pymon`. Add `--no-monitor` to turn it off, for example when several test runs are active at the same time.

`pytest-cov`, which generates code coverage reports, is not part of the group. Install it separately if you need it.

## Basic Testing Workflow

Testing goals mainly focus on three aspects:

First is **execution time**. In basic test results, we need to use plugins to achieve high-precision time measurement, such as:

```python
@pytest.mark.benchmark(timer=time.perf_counter)
```

Benchmark provides a baseline testing method for code execution time, including multiple runs and warm-ups, to avoid inaccuracies caused by system fluctuations.

![image-20251123232125843](https://s2.loli.net/2025/11/23/Dz4Fn1UqeHWI8kL.png)

Second is **memory usage**. Using `pytest --memray` activates the plugin to calculate memory consumption during execution. Note that when the plugin is active, execution time may be inaccurate, so focus only on memory usage.

![image-20251123232751227](https://s2.loli.net/2025/11/23/DHk4Xa7KLiFhBAN.png)

Finally, **correctness of results**. Judging whether the code runs correctly depends on the purpose of the code. For example, for noise reduction code, one should compare the signal after denoising with the original signal's SNR and similarity, using these two metrics for judgment. We won't go into detail here; each code has its own testing requirements. Design them according to the situation. Basic methods include:

- Quantitative metric testing
- Comparison with a simple reference calculation that follows the definition of the algorithm

## Overview of Existing Tests

| Topic | Files in `tests/` |
| --- | --- |
| Reading and writing spectra | `test_read.py`, `test_swap.py`, `test_ms_data_manager_zarr.py`, `test_export_imzml.py`, `test_meta_data.py` (metadata) |
| Preprocessing of spectra | `test_baseline.py`, `test_noise_reduction.py`, `test_normalization.py`, `test_est.py` (noise estimation) |
| Peak picking and alignment | `test_peak_kernels.py` (also baseline, noise estimation, and normalization), `test_peak_pick.py`, `test_peak_alignment.py` |
| Peak filtering | `test_isotope_filter.py`, `test_adduct_filter.py`, `test_peak_filter.py` (statistical and isotope filters) |
| Preprocessing pipeline | `test_async_pipeline.py`, `test_numba_runtime.py`, `test_main_plot.py` (the example script `main.py`) |
| Ion images | `test_ion_image_binary.py`, `test_ion_image_h5.py`, `test_ion_image_zarr.py`, `test_ion_image_dataloader_benchmark.py`, `test_plot_ion_image.py` |
| UMAP and KMeans | `test_umap_kmeans.py` |
| Utility functions | `test_tools.py` |
| Agent skills | `test_agent_skills.py` checks that the skills only name tools and parameters that exist in mzorbit; it is skipped if mzorbit is not installed. `agent_evals/` measures which skill a request loads and is run by hand |

### Tests Without Example Data

The following files create their own small datasets and run in any checkout:

```bash
pytest tests/test_peak_kernels.py tests/test_isotope_filter.py tests/test_adduct_filter.py
pytest tests/test_ms_data_manager_zarr.py tests/test_numba_runtime.py tests/test_main_plot.py
pytest tests/test_meta_data.py tests/test_agent_skills.py
```

The tests of mzorbit do not need example data either. Install both packages with `uv sync --all-packages --extra mcp`, then run `pytest mzorbit/tests`.

### Tests With Example Data

The other tests read real data from the `data/` folder, which is not part of the repository. Most of them use `data/example.imzML` (with `data/example.ibd`). Some expect other file names, which are defined at the beginning of the test file, for example `data/picked.imzML` for a dataset after peak picking. If a file is missing, most of these tests are skipped, and some fail.

On macOS and Linux, the reading benchmarks in `test_read.py` run `sudo purge` to clear the disk cache, so the terminal may ask for your password. The `purge` command exists only on macOS.

The following environment variables are optional:

| Variable | Effect |
| --- | --- |
| `MASSFLOW_EXAMPLE_IMZML` | Path of the dataset used by `test_ion_image_zarr.py` |
| `MASSFLOW_BENCH_ROUNDS` | Number of benchmark rounds in `test_ion_image_zarr.py`, default `1` |
| `MASSFLOW_PURGE_PASSWORD` | If set, the ion-image benchmarks clear the disk cache of macOS with `sudo purge` before reading, and this password is passed to `sudo` |

## Contributing Tests

We strongly recommend including corresponding test cases when submitting new features or bug fixes.

1. Place new test files in the `tests/` directory.
2. File names must start with `test_`, for example `test_noise_reduction.py`.
3. Prefer small synthetic data that the test creates itself, so that it runs in any checkout.
