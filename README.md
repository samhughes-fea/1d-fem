# 1d-fem

[![tests](https://github.com/samhughes-fea/1d-fem/actions/workflows/pytest.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/1d-fem/actions/workflows/pytest.yml)
[![CodeQL](https://github.com/samhughes-fea/1d-fem/actions/workflows/codeql.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/1d-fem/actions/workflows/codeql.yml)
[![docs](https://github.com/samhughes-fea/1d-fem/actions/workflows/docs.yml/badge.svg?branch=main)](https://samhughes-fea.github.io/1d-fem/)
[![docs audit](https://github.com/samhughes-fea/1d-fem/actions/workflows/doc-audit.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/1d-fem/actions/workflows/doc-audit.yml)
[![release](https://img.shields.io/github/v/tag/samhughes-fea/1d-fem?label=release&sort=semver)](https://github.com/samhughes-fea/1d-fem/releases)
[![python](https://img.shields.io/python/required-version-toml?tomlFilePath=https://raw.githubusercontent.com/samhughes-fea/1d-fem/main/pyproject.toml)](pyproject.toml)
[![licence](https://img.shields.io/github/license/samhughes-fea/1d-fem?label=licence)](LICENSE)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

Beam finite elements in 3D for slender composite structures: blades, wings and spars.
A job is a directory of text files; 1d-fem solves it and writes the results, from nodal
displacements down to ply stresses and failure margins at every Gauss point.

- **Elements:** Euler-Bernoulli, Timoshenko, Levinson and Reddy (third-order shear),
  Benscoter (restrained warping) and GBT (cross-section distortion) beams, plus bars and
  trusses; total-Lagrangian, corotational and geometrically exact beams for large
  rotations. Tapered and pretwisted elements. [Element types](docs/api/elements.md).
- **Sections:** anisotropic thin-walled sections from walls and ply layups (multi-cell,
  open or closed), and 2D layered finite-element sections for thick walls. Each gives the
  coupled 6 x 6 stiffness, mass, warping and GBT modes, and recovers wall, ply and
  interlaminar stresses. [Thin-walled](docs/element_library/thin_walled_section_analysis.md),
  [2D](docs/element_library/solid_section_analysis.md).
- **Analyses:** linear and nonlinear static (Newton, arc length), eigen, linear buckling
  (global, local and distortional with GBT), P-delta, harmonic and transient. Rotating
  structures (centrifugal stiffening, spin softening, gyroscopic terms) and follower loads.
- **Composite design:** ply failure criteria (maximum stress, Tsai-Wu, Hashin, Puck) and
  exact sensitivities of displacements and frequencies to ply angles and thicknesses.
- **Blades:** a beam model of a blade straight from an implicit-geometry-kernel loft.

## Install

Python 3.11 or later. 1d-fem is the `onedfem` package (`src/onedfem`). There is no release
on PyPI yet; install it from GitHub:

```bash
pip install "onedfem @ git+https://github.com/samhughes-fea/1d-fem"            # with its section provider
pip install "onedfem[geometry] @ git+https://github.com/samhughes-fea/1d-fem"  # and blade geometry
```

or, to run the examples, validation and tests, from a clone:

```bash
pip install -r requirements/sections.txt -r requirements/geometry.txt
pip install -e ".[test]"
```

The repository keeps the code in `src/onedfem` and, outside the package, the examples, the
validation and verification cases with their reference data (`validation/`,
`verification/`), the tracked result trees (`results/`) and the job directories (`jobs/`).

## Running a job

```python
from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory

results = setup_job_results_directory("my_job")    # under results/
process_job("path/to/my_job", results, {}, {})
```

`onedfem-run-jobs` (or `python -m onedfem.workflow_orchestrator.run_job`) runs every
`jobs/job_*` directory of the project root: the repository in a clone, otherwise the working
directory or `ONEDFEM_PROJECT_ROOT`. A job
directory holds:

| File | Content |
|---|---|
| `grid.txt` | Node coordinates |
| `element.txt` | Element connectivity and type |
| `material.txt`, `section.txt` | Isotropic material and section properties per element |
| `simulation_settings.txt` | Analysis type and solver options ([taxonomy](docs/conventions/SIMULATION_SETTINGS_TAXONOMY.md)) |
| `point_load.txt`, `distributed_load.txt` | Loads |
| `prescribed_displacement.txt` | Supports |
| `laminate.txt`, `section_geometry.txt`, `element_section.txt` | Optional: composite thin-walled or 2D sections ([format](docs/conventions/JOB_INPUT_THIN_WALLED_SECTIONS.md)) |
| `section_matrix.txt` | Optional: sections given as 6 x 6 stiffness and mass tables (BeamDyn, windIO, VABS, BECAS) ([format](docs/conventions/JOB_INPUT_THIN_WALLED_SECTIONS.md#section_matrixtxt-optional)) |
| `section_taper.txt`, `precurvature.txt` | Optional: taper and pretwist |
| `follower_load.txt` | Optional: follower loads ([format](docs/conventions/JOB_INPUT_FOLLOWER_LOADS.md)) |
| `ply_strength.txt` | Optional: ply failure margins ([ply_failure](docs/element_library/ply_failure.md)) |
| `section_forces.txt` | Optional: ply checks and their envelope under section forces from other tools ([format](docs/element_library/ply_failure.md#under-section-forces-from-elsewhere-with-an-envelope)) |
| `layup_sensitivity.txt` | Optional: layup sensitivities ([layup_sensitivity](docs/element_library/layup_sensitivity.md)) |

The examples write their jobs with `examples/thin_walled/common.py`, which is the quickest
way to see each file's format.

## Examples

| Example | What it shows |
|---|---|
| [thin_walled](examples/thin_walled/README.md) | Composite box spars, channels, I-beams and a three-cell blade section: beam theories against each other, buckling, large twist, ply failure, GBT local buckling and layup sensitivities |
| [blade_beam](examples/blade_beam/README.md) | A beam of the outboard IEA 15 MW blade built from a loft, against a shell model |
| [blade_section_2d](examples/blade_section_2d/README.md) | 2D layered section of an IEA 15 MW blade section: ply and interlaminar stresses |
| [rotating_beam](examples/rotating_beam/README.md) | Rotating beams: centrifugal stiffening, spin softening and the Campbell diagram |
| [follower_loads](examples/follower_loads/README.md) | Follower forces and moments at large rotation |
| [iea15mw](examples/iea15mw/README.md) | The IEA 15 MW blade stations shared by the blade examples |

Every figure is drawn from the FEA data itself: element shape-function interpolation along
the beam, Gauss-point values and their shape-function projections on sections.

## Related repositories

| Repository | Owns | Relation to 1d-fem |
|---|---|---|
| implicit-geometry-kernel | blade and section geometry (airfoils, lofts, `section_at(z)`) | optional; `src/onedfem` reads its geometry duck typed and never imports it |
| laminate-constitutive-model | materials, plies, laminates, ABD, failure criteria | used through anisotropic-section-model (ply failure criteria; its laminates plug into the section walls) |
| shell-fem | shell and solid FE, blade shell models (linear static) | shell reference in examples and validation only |
| anisotropic-section-model | every section's properties (isotropic, asymmetric and anisotropic sections; thin-walled, 2D, GBT and 6 x 6 tables), stress recovery, ply failure, layup derivatives | the **section provider**, a core dependency, loaded at run time through `onedfem.sections` |
| 1d-fem | beam solver for all analysis types, section job input and stress output | imports none of the others |

`tests/test_repo_boundaries.py` fails if library code imports any of them. The split with
anisotropic-section-model is one section at a station there, everything along the span here
(its [docs/d/D10_package_boundary.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/docs/d/D10_package_boundary.md)).
Sections are a plug-in: `onedfem.sections` defines what 1d-fem needs from a section provider
(`PROVIDER_MODULES`, and the contract version `SECTION_API`, which the provider must meet)
and imports the provider the first time a section is used.
anisotropic-section-model is the default and can be swapped with
`set_section_provider("other_package")`. The provider hands out sections in the blade
frame B (section contract 3.0), and 1d-fem converts each once to its beam axes (beam axis
x, strains `[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]`); for the maps and BeamDyn's
order see [docs/conventions/SECTION_STIFFNESS_ORDER.md](docs/conventions/SECTION_STIFFNESS_ORDER.md).

## Documentation

The documentation site (user guide, theory, examples, validation and the API reference)
is built from these pages with Sphinx and published to GitHub Pages:
<https://samhughes-fea.github.io/1d-fem/>. To build it locally see
[docs/site/docs_site.md](docs/site/docs_site.md).

- [docs/api](docs/api/README.md): API reference, generated from the docstrings.
- [docs/element_library](docs/element_library/): theory of each element, section model and
  feature, with its checks.
- [docs/conventions](docs/conventions/README.md): job file formats, DOF layout and coding
  standards.
- [docs/CHANGELOG.md](docs/CHANGELOG.md).

## Testing

```bash
pip install -e ".[test]"
python -m pytest tests -q -n auto
```

CI ([.github/workflows/pytest.yml](.github/workflows/pytest.yml)) runs on Python 3.11 and
3.12 with `FEM_FORMULATION_CACHE_STRICT_SHAPE=1`, so a missing Gauss `shape_functions` cache
fails fast. Set it locally to match:

```bash
export FEM_FORMULATION_CACHE_STRICT_SHAPE=1
```

Smoke jobs with warping are under [`jobs/`](jobs/README_JOBS.md)
(`job_smoke_nl_eb_warp`, `job_smoke_nl_ts_warp`).


## License

MIT, see [LICENSE](LICENSE).
