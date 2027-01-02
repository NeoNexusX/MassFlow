# MassFlow

[![许可证 SXO-NCL-1.0](.github/readme/license.svg)](LICENSE) [![仅限非商业使用](.github/readme/non-commercial.svg)](LICENSE.zh-CN.md)

[English](README.md) | 简体中文

MassFlow 是一个用于质谱成像（MSI）数据预处理和管理的模块化框架。

## 安装

需要 Python 3.12 或更高版本。

```bash
pip install massflow
```

## 接入 AI 智能体（MCP + Skills）

在 Claude Code、opencode 等客户端中，可以直接用自然语言让 MassFlow 完成质控、预处理和空间分析。这需要两部分配合：

- **mzorbit MCP 服务**：为模型提供读取 imzML、质控、预处理、聚类和化合物注释等工具。
- **Skills**：告诉模型处理流程，以及哪些决定要先问你。

### 安装

`pip install massflow` 不包含这两部分，需要克隆仓库。请先安装 [git](https://git-scm.com/) 和 [uv](https://docs.astral.sh/uv/)。`mzorbit` 子模块通过 SSH 拉取，因此还需要[为 GitHub 账号配置 SSH 密钥](https://docs.github.com/zh/authentication/connecting-to-github-with-ssh)。

```bash
git clone -b feature/agent --recurse-submodules https://github.com/NeoNexusX/MassFlow.git
cd MassFlow
uv sync --all-packages --extra mcp
```

以后更新依赖时也请使用这条完整的 `uv sync` 命令，不带参数的 `uv sync` 会卸载 `mzorbit`。

### 启用 MCP 服务

在仓库根目录为你的客户端生成配置。如果配置文件已经存在，请不要覆盖，只把输出中的 `mzorbit` 这一项合并进去。

```bash
# Claude Code
uv run mzorbit-mcp-server --print-config claude > .mcp.json

# opencode
uv run mzorbit-mcp-server --print-config opencode > opencode.json
```

然后在仓库根目录重新启动客户端。Claude Code 首次启动时会询问是否使用 `mzorbit`，选择同意即可。要确认连接成功，可以在 Claude Code 中输入 `/mcp`，或在终端运行 `opencode mcp list`。

### 启用 Skills

无需安装。在仓库内启动 Claude Code 或 opencode 时，会自动加载 `.claude/skills/` 中的 Skills。之后直接描述任务即可，例如：

> 帮我看看 /data/msi/kidney.imzML 的数据质量，能不能用来做脂质成像

在仓库外使用、接入其他客户端以及常见问题，请参阅[完整安装指南](docs/zh/agent_setup.md)。

## 文档

https://neonexusx.github.io/MassFlow/zh/

## 许可证

MassFlow 采用 [SpatialXomics 非商业许可协议 v1.0（SXO-NCL-1.0）](LICENSE.zh-CN.md)，仅限非商业使用。商业使用须事先取得相关权利人的书面授权。
