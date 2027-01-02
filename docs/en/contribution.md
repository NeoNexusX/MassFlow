# Contributing Guidelines

Welcome to contribute to MassFlow! This document provides a unified workflow and quality standards for multi-person collaboration, ensuring organized division of labor, stable code, and controllable releases.

## Quick Start
- After forking the repository, first switch to the remote `dev` branch and create your working branch (see branch naming rules below).
- Install the recommended Cursor/Trae/VSCode extensions locally (see [Editor and Tools](#editor-and-tools)). PyCharm users can skip this.
- Install dependencies and development environment:
  ```bash
  # Ensure uv is installed
  git submodule update --init
  uv sync --group dev
  ```
  `uv.lock` also covers the `mzorbit` submodule. While the `mzorbit/` folder is empty, `uv` removes those packages from `uv.lock`; do not commit that change.
- Follow the [naming conventions](./naming-conventions.md) and the code style (`.pylintrc`).
- After completing the task, submit a PR, self-check against the review checklist, and request a review.

## Branch Strategy
- `dev`: Main development branch, used for daily development work, merged after review by designated personnel.
  - Feature: `feature/<topic>` (e.g., `feature/imzml-import`)

- `main`: Protected branch, only merged via admin-reviewed PRs; kept stable and releasable.
- Merge policy: Prefer squash merge to keep commit history clean; use rebase when necessary to clean up commit records.

## Submission Workflow (Issue → Branch → PR)
1. Claim Issue: Before starting each new issue, delete the previous repository [including local and online content].
2. Create Branch: Create your working branch from `dev`, following the branch strategy above.
3. Develop and Self-check: Follow code standards, run local checks, and write necessary tests [you can submit a PR first and write test code as requested by the reviewer].
4. Submit PR:
   - Concise title (Conventional Commits recommended): e.g., `feat(msi): add HDF5 group writer`
   - Complete description: key changes, impact scope, testing points (`Closes #<id>`). AI generation is recommended.
   - Request review: designate module owner or code owner.
5. Review and Merge: AI preliminary review → Fix comments → Owner review → Meet checklist → Merge to `dev`.

## Commit Message Guidelines
- Conventional Commits are recommended:
  - `feat: <description>` New feature
  - `fix: <description>` Bug fix
  - `docs: <description>` Documentation update
  - `refactor: <description>` Refactor without affecting function
  - `test: <description>` Test related
- Example: `feat(data-manager): support split/merge write modes`

## Code Standards and Naming
- Follow the [naming conventions](./naming-conventions.md):
  - Classes: `PascalCase`, keep the usual form of abbreviations (e.g., `MSDataManagerImzML`)
  - Functions/variables/files: `snake_case` (e.g., `load_head_data`)
  - Attributes: internal attributes start with an underscore (e.g., `_mz_list`) and are made available through `@property` where needed (`mz_list`)
- Unified style and static checks:
  - Run `pylint` (following `.pylintrc`), `black`, `isort`. `black` is part of the `dev` group; install `pylint` and `isort` separately or use the editor extensions

## Editor and Tools
- Cursor/Trae/VSCode:
  - Install recommended extensions (Python, Pylance, Pylint, Ruff, Black, isort, Jupyter, Markdownlint, GitLens, H5Web)
- Optional: Enable Format on Save and configure Black/isort consistency.

## Testing and Quality Assurance
- Test scope:
  - Unit tests: Module methods and critical paths (loading, writing, filtering, visualization)
  - Integration tests: End-to-end path from data file to processing output (lightweight data)
- Run tests:
  ```bash
  uv run pytest
  ```
  See the [Testing Guide](./testing_guide.md) for the required data and options.
- Local checks (recommended as a pre-commit step):
  - No errors, 10 rounds of running passed

## PR Review Checklist
- Naming style and module boundaries are consistent; interfaces and data contracts comply with conventions
- No obvious performance or memory issues; avoid unnecessary copies/allocations
- Assertions and error handling are in place; edge cases are covered
- Documentation updates (README/Chinese docs/examples) are in place
- Passed local and CI checks; new/updated tests cover critical logic
- Clear change description

## Contact
- For questions and support needs, please submit an Issue in the repository; or @ the person in charge in the PR for discussion.
