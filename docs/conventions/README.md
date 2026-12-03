# 1D FEM project conventions

Standards for this repository: **1D finite-element beam/frame models in 3D space** (six DOF per node by default), text-driven jobs, and research-oriented validation.

| Document | Scope |
|----------|--------|
| [API_STANDARDS.md](API_STANDARDS.md) | Weak-form assembly (**B**, **D**, **J**), equivalent nodal loads (**N**, **f**), linear `utilities/` layout, nonlinear TL extension, runners and parsers. |
| [Development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards) | The shared development standard (kept in its own repository): commits, pull requests, labels, releasing, versioning, CI, testing, documentation. |
| [RELEASING.md](RELEASING.md) | This repository's release specifics, on top of the shared releasing standard. |
| [TESTING_STANDARDS.md](TESTING_STANDARDS.md) | Pytest layout under [tests/](../../tests), naming, fixtures. |
| [FORMULATION_DOCSTRING_STANDARDS.md](FORMULATION_DOCSTRING_STANDARDS.md) | Checklist for element and utility docstrings (shapes, DOF order, limits). Includes **tensor / Voigt contract** and **weak-form Gauss assembly** for all tensors. |
| [weak_form_audit.md](../element_library/weak_form_audit.md) | Per-element matrix: which outputs are Gauss-integrated vs documented exceptions. |

**Running tests:** From the repository root, ensure `1d-fem` is on `PYTHONPATH` (or run from root with `python -m pytest`). See root [pytest.ini](../../pytest.ini).

**Jobs:** Input layout and benchmarks are described under [jobs/README_JOBS.md](../../jobs/README_JOBS.md).
