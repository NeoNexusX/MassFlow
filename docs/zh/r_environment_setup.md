# R 环境设置指南

MassFlow 的默认预处理功能由自身的 Python 实现完成，同时也提供 Cardinal 的接口。

只有在明确选择 `backend="cardinal"`，需要兼容已有 Cardinal 工作流或进行方法比较时，才需要安装并配置 R 环境。

本文档介绍如何安装所需的软件包，以及如何设置 R 的安装路径。



作者：董乐强，董京伟

**问题反馈：** 如果在使用 MassFlow 或阅读文档时发现问题，可通过 [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues) 提交反馈，或联系邮箱：707244007@qq.com。

## 1. 安装

使用 Cardinal 后端需要：

1. 安装 [R](https://www.r-project.org/)。
2. 安装 R 包 Cardinal。在 R 中运行以下命令，它依赖的包（例如 S4Vectors）会自动安装：

   ```r
   install.packages("BiocManager")
   BiocManager::install("Cardinal")
   ```

3. 安装 Python 包 `rpy2`，它属于可选依赖组 `r`：

   ```bash
   pip install "massflow[r]"
   ```

   如果使用的是克隆下来的仓库，请改用 `uv sync --extra r`。

## 2. R 环境检测机制

在初始化 R 环境时，MassFlow 会按照以下优先级顺序查找 R 的安装路径（`R_HOME`）：

1. **函数参数**：调用初始化函数时直接传递的路径。
2. **环境变量 `R_HOME`**：在操作系统环境变量中设置的 `R_HOME`。
3. **默认配置**：通过 `set_default_r_home` 设置的路径。
4. **自动检测**：尝试通过系统命令（`R RHOME`）自动获取 R 安装路径。

如果通过上述任何一种方法都无法找到有效的 R 路径，程序将抛出错误。

R 环境在每个 Python 进程中只初始化一次：第一次运行 `backend="cardinal"` 的步骤时，或者调用 `init_r_environment()` 时。请在此之前设置路径，之后再修改不会生效。

## 3. 如何配置 R 路径

### 方法 1：使用环境变量（推荐）

在运行 Python 脚本之前，请将系统环境变量 `R_HOME` 设置为 R 的安装目录。

**Windows PowerShell 示例：**

```powershell
$env:R_HOME = "C:\Program Files\R\R-4.3.1"
python main.py
```

**Linux/macOS 示例：**

```bash
export R_HOME=/usr/lib/R
python main.py
```

### 方法 2：在代码中设置默认路径

在 R 环境初始化之前，使用 `set_default_r_home` 函数设置默认的 R 路径。路径不存在时抛出 `FileNotFoundError`。如果设置了环境变量 `R_HOME`，则优先使用环境变量。

```python
from massflow.r_preprocess import set_default_r_home

# Set R installation path
set_default_r_home("C:\\Program Files\\R\\R-4.3.1")

# Proceed with other operations
from massflow.r_preprocess import init_r_environment
env = init_r_environment()
```

### 方法 3：在初始化时指定路径

在初始化 R 环境时，直接传入 `r_home` 参数。

```python
from massflow.r_preprocess import init_r_environment

# Initialize and specify path
env = init_r_environment(r_home="C:\\Program Files\\R\\R-4.3.1")
```

## 4. 内存上限

如果没有设置 `R_MAX_VSIZE` 和 `R_MAX_MEM_SIZE`，MassFlow 会把两者都设为 `32Gb`。需要其他上限时，请在 R 环境初始化之前设置环境变量 `MASSFLOW_R_MAX_VSIZE` 和 `MASSFLOW_R_MAX_MEM_SIZE`，例如：

```bash
export MASSFLOW_R_MAX_VSIZE=64Gb
export MASSFLOW_R_MAX_MEM_SIZE=64Gb
```

## 5. 常见问题

缺少 `rpy2` 时抛出 `ImportError`。初始化 R 环境时的其他问题会以 `RuntimeError` 结束，具体原因显示在它上方的报错信息中。解决问题后，可以在同一个 Python 进程中重新初始化。

### `R_HOME not found` 错误

出现此错误说明 MassFlow 无法自动找到 R。请检查 R 是否已安装，或按照上文“如何配置 R 路径”中的方法手动指定路径。

### 缺少 `rpy2` 或 R 包

如果报错信息提到 `rpy2`，请按上文说明安装该 Python 包。如果提到 Cardinal 或 S4Vectors，请在 `R_HOME` 指向的那个 R 中安装对应的 R 包。

### 与 `UnicodeDecodeError` 相关的错误

初始化 R 时，MassFlow 会设置环境变量 `LANGUAGE=en` 和 `LC_ALL=C`，使 R 以英文输出信息，从而避免字符编码问题；初始化结束后恢复原来的值。通常情况下，无需用户手动干预。
