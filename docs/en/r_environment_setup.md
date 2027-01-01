# R Environment Setup Guide

MassFlow's default preprocessing functions are implemented in Python by MassFlow itself. MassFlow also provides an interface to Cardinal.

You only need to install and configure an R environment when you explicitly select `backend="cardinal"`, need compatibility with an existing Cardinal workflow, or want to compare methods.

This page explains how to install the required packages and how to set the R installation path.



Authors: Leqiang Dong, Jingwei Dong

**Feedback:** If you find any problems while using MassFlow or reading the documentation, you can submit feedback through [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues), or contact us by email at 707244007@qq.com.

## 1. Installation

The Cardinal backend needs three things:

1. An installation of [R](https://www.r-project.org/).
2. The R package Cardinal. Run the following commands in R; the packages that Cardinal depends on, such as S4Vectors, are installed automatically:

   ```r
   install.packages("BiocManager")
   BiocManager::install("Cardinal")
   ```

3. The Python package `rpy2`, which is installed with the optional dependency group `r`:

   ```bash
   pip install "massflow[r]"
   ```

   If you work with a clone of the repository, use `uv sync --extra r` instead.

## 2. R Environment Detection

When the R environment is initialized, MassFlow searches for the R installation path (`R_HOME`) in the following order of priority:

1. **Function parameter**: a path passed directly when the initialization function is called.
2. **`R_HOME` environment variable**: the `R_HOME` value configured in the operating-system environment variables.
3. **Default configuration**: the path set through `set_default_r_home`.
4. **Automatic detection**: MassFlow attempts to obtain the R installation path with a system command (`R RHOME`).

If no valid R path can be found by any of these methods, the program raises an error.

The R environment is initialized once per Python process: by the first step that uses `backend="cardinal"`, or by calling `init_r_environment()`. Set the path before that; changing it afterward has no effect.

## 3. How to Configure the R Path

### Method 1: Use an Environment Variable (Recommended)

Before running your Python script, set the system environment variable `R_HOME` to the R installation directory.

**Windows PowerShell example:**

```powershell
$env:R_HOME = "C:\Program Files\R\R-4.3.1"
python main.py
```

**Linux/macOS example:**

```bash
export R_HOME=/usr/lib/R
python main.py
```

### Method 2: Set the Default Path in Code

Use the `set_default_r_home` function before the R environment is initialized. A path that does not exist raises a `FileNotFoundError`. If the environment variable `R_HOME` is set, it takes precedence over this default.

```python
from massflow.r_preprocess import set_default_r_home

# Set R installation path
set_default_r_home("C:\\Program Files\\R\\R-4.3.1")

# Proceed with other operations
from massflow.r_preprocess import init_r_environment
env = init_r_environment()
```

### Method 3: Specify the Path During Initialization

Pass the `r_home` argument directly when initializing the R environment.

```python
from massflow.r_preprocess import init_r_environment

# Initialize and specify path
env = init_r_environment(r_home="C:\\Program Files\\R\\R-4.3.1")
```

## 4. Memory Limit

If `R_MAX_VSIZE` and `R_MAX_MEM_SIZE` are not set, MassFlow sets both to `32Gb`. To use a different limit, set the environment variables `MASSFLOW_R_MAX_VSIZE` and `MASSFLOW_R_MAX_MEM_SIZE` before the R environment is initialized, for example:

```bash
export MASSFLOW_R_MAX_VSIZE=64Gb
export MASSFLOW_R_MAX_MEM_SIZE=64Gb
```

## 5. Common Problems

If `rpy2` is missing, an `ImportError` is raised. Other problems that occur while the R environment is being initialized end with a `RuntimeError`; the actual reason is shown above it in the traceback. After you have fixed the problem, you can initialize R again in the same Python process.

### `R_HOME not found` Error

If you encounter this error, MassFlow was unable to locate R automatically. Check whether R is installed, or manually specify the path using one of the methods described above under “How to Configure the R Path.”

### `rpy2` or an R Package Is Missing

If the message mentions `rpy2`, install the Python package as described above. If it mentions Cardinal or S4Vectors, install the R package in the same R installation that `R_HOME` points to.

### Errors Related to `UnicodeDecodeError`

While R is being initialized, MassFlow sets the environment variables `LANGUAGE=en` and `LC_ALL=C` so that R reports its messages in English. This avoids character-encoding problems. The previous values are restored afterward. In most cases, no manual user intervention is required.
