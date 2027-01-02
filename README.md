# MassFlow

[![License SXO-NCL-1.0](.github/readme/license.svg)](LICENSE) [![Non-commercial use only](.github/readme/non-commercial.svg)](LICENSE)

English | [简体中文](README_CN.md)

MassFlow is a modular framework for preprocessing and managing mass spectrometry imaging (MSI) data.

## Installation

Python 3.12 or later is required.

```bash
pip install massflow
```

## AI agent (MCP + Skills)

In clients such as Claude Code and opencode, you can ask MassFlow in plain language to check data quality, preprocess data and run spatial analysis. This takes two parts working together:

- **mzorbit MCP server**: gives the model tools to read imzML, check quality, preprocess, cluster and annotate compounds.
- **Skills**: tell the model which workflow to follow and which decisions to ask you about first.

### Install

`pip install massflow` does not include these two parts, so you need to clone the repository. Install [git](https://git-scm.com/) and [uv](https://docs.astral.sh/uv/) first. The `mzorbit` submodule is fetched over SSH, so you also need an [SSH key on your GitHub account](https://docs.github.com/en/authentication/connecting-to-github-with-ssh).

```bash
git clone -b feature/agent --recurse-submodules https://github.com/NeoNexusX/MassFlow.git
cd MassFlow
uv sync --all-packages --extra mcp
```

Use this full `uv sync` command for later updates too. A plain `uv sync` uninstalls `mzorbit`.

### Enable the MCP server

From the repository root, generate the config for your client. If the config file already exists, don't overwrite it; merge in only the `mzorbit` entry from the output.

```bash
# Claude Code
uv run mzorbit-mcp-server --print-config claude > .mcp.json

# opencode
uv run mzorbit-mcp-server --print-config opencode > opencode.json
```

Then restart the client from the repository root. The first time, Claude Code asks whether to use `mzorbit`; approve it. To check the connection, type `/mcp` in Claude Code or run `opencode mcp list` in a terminal.

### Enable the Skills

There is nothing to install. Claude Code and opencode load the Skills in `.claude/skills/` automatically when you start them inside the repository. Then just describe your task, for example:

> Check the data quality of /data/msi/kidney.imzML. Is it good enough for lipid imaging?

For use outside the repository, other clients and troubleshooting, see the [full setup guide](docs/en/agent_setup.md).

## Documentation

https://neonexusx.github.io/MassFlow/

## License

MassFlow is available for non-commercial use under the [SpatialXomics Non-Commercial License v1.0 (SXO-NCL-1.0)](LICENSE). Commercial use requires prior written permission from the relevant rights holders.
