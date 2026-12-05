# Contributing

The rules are in [AGENTS.md](AGENTS.md) and the shared standard in
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards): work through a
pull request with a Conventional Commit title, one concern per pull request, and a
line in [docs/CHANGELOG.md](docs/CHANGELOG.md) under `## [Unreleased]` ending with
the PR number.

## Checks

CI runs the same checks (`tests.yml`, the shared test workflow: jobs `lint`, `pytest`, `core-install` and `examples`, joined in `tests / result`; a pull request runs the tests not marked `slow`; typing level and next steps under `[tool.mypy]` in `pyproject.toml`). System package: `libgeos-dev`, for the
optional geometry kernel.

```bash
pip install -r requirements/lint.txt && ruff check . && mypy
pip install -r requirements/ci.txt && pip install -e .
pip install -r requirements/sections.txt -r requirements/geometry.txt
FEM_FORMULATION_CACHE_STRICT_SHAPE=1 python -m pytest tests -q -n auto
```

This repository's own conventions are in the
[development manual](docs/d/index.md).
