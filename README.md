# 1d-fem

[![tests](https://github.com/samhughes-fea/1d-fem/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/1d-fem/actions/workflows/tests.yml)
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
  rotations. Tapered and pretwisted elements. [Element types](https://samhughes-fea.github.io/1d-fem/docs/u/api/elements.html).
- **Sections:** anisotropic thin-walled sections from walls and ply layups (multi-cell,
  open or closed), and 2D layered finite-element sections for thick walls. Each gives the
  coupled 6 x 6 stiffness, mass, warping and GBT modes, and recovers wall, ply and
  interlaminar stresses. [Thin-walled](docs/r/R15_thin_walled_sections.md),
  [2D](docs/r/R18_solid_sections.md).
- **Analyses:** linear and nonlinear static (Newton, arc length), eigen, linear buckling
  (global, local and distortional with GBT), P-delta, harmonic and transient. Rotating
  structures (centrifugal stiffening, spin softening, gyroscopic terms) and follower loads.
- **Composite design:** ply failure criteria (maximum stress, Tsai-Wu, Hashin, Puck) and
  exact sensitivities of displacements and frequencies to ply angles and thicknesses.
- **Blades:** a beam model of a blade straight from an implicit-geometry-kernel loft.

## Install

Python 3.11 or later. 1d-fem is the `onedfem` package (`src/onedfem`). Neither it nor its
section provider is on PyPI yet. `pyproject.toml` declares the range of each neighbour this
1d-fem works with (anisotropic-section-model, laminate-constitutive-model and, for blades,
implicit-geometry-kernel); `requirements/` holds the exact tags it is tested on. Install those
first, then 1d-fem from GitHub:

```bash
R=https://raw.githubusercontent.com/samhughes-fea/1d-fem/main/requirements
pip install -r $R/sections.txt                                                 # its section provider
pip install -r $R/geometry.txt                                                 # and blade geometry (optional)
pip install "onedfem[plot] @ git+https://github.com/samhughes-fea/1d-fem"      # 1d-fem, with figures (matplotlib)
```

An orchestrator that runs several of these packages together pins the exact version of each
itself, within these ranges.

The solvers need no plotting library. The visualisers need matplotlib, which comes with the
`plot` extra; without it they stop with a message naming the extra.

or, to run the examples, validation and tests, from a clone:

```bash
pip install -r requirements/sections.txt -r requirements/geometry.txt
pip install -e ".[test]"
```

The repository keeps the code in `src/onedfem` and, outside the package, the examples, the
validation and verification cases with their reference data (`validation/`,
`verification/`) and the job directories (`jobs/`). Jobs write their output under `results/`,
which git ignores: run outputs are not committed.

## Running a job

```python
from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory

results = setup_job_results_directory("my_job")    # under results/
process_job("path/to/my_job", results, {}, {})
```

To drive a runner yourself, for example several load cases on one beam, read the job
directory into the runners' inputs with `load_job`:

```python
from onedfem import LinearStaticSimulationRunner, load_job

model = load_job("path/to/my_job", "work/my_job")     # parsed, sections attached, holds merged
built = model.build(mass=True)                         # elements, stiffness, force and mass objects
runner = LinearStaticSimulationRunner(**built.static_runner_inputs(job_name="case_1"))
runner.prescribed_displacements = model.prescribed_displacements
case_2 = built.with_loads(point_loads=other_point_loads, work_dir="work/case_2")  # same stiffness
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
| `simulation_settings.txt` | Analysis type and solver options ([taxonomy](docs/u/U4_analysis_settings.md)) |
| `point_load.txt`, `distributed_load.txt` | Loads |
| `prescribed_displacement.txt` | Supports |
| `laminate.txt`, `section_geometry.txt`, `element_section.txt` | Optional: composite thin-walled or 2D sections ([format](docs/u/U6_thin_walled_section_input.md)) |
| `section_matrix.txt` | Optional: sections given as 6 x 6 stiffness and mass tables (BeamDyn, windIO, VABS, BECAS) ([format](docs/u/U6_thin_walled_section_input.md#section_matrixtxt-optional)) |
| `section_taper.txt`, `precurvature.txt` | Optional: taper and pretwist |
| `follower_load.txt` | Optional: follower loads ([format](docs/u/U7_follower_load_input.md)) |
| `thermal_load.txt` | Optional: temperature and moisture changes of elements on 2D sections ([U6](docs/u/U6_thin_walled_section_input.md)) |
| `section_load.txt` | Optional: loads on part of a 2D section, self-weight and spread end loads of mode-basis beams ([U6](docs/u/U6_thin_walled_section_input.md)) |
| `ply_strength.txt` | Optional: ply failure margins ([ply_failure](docs/r/R20_ply_failure.md)) |
| `section_forces.txt` | Optional: ply checks and their envelope under section forces from other tools ([format](docs/r/R20_ply_failure.md#under-section-forces-from-elsewhere-with-an-envelope)) |
| `layup_sensitivity.txt` | Optional: layup sensitivities ([layup_sensitivity](docs/r/R21_layup_sensitivity.md)) |

The examples write their jobs with `examples/_shared/thin_walled_jobs.py`, which is the quickest
way to see each file's format.

## Examples

Eleven worked examples in five groups, each checked against a reference: thin-walled
composite beams (01 to 04: box spar, three-cell blade section, ply failure, layup
sensitivities), buckling (05, 06), large rotation (07, 08), dynamics (09, 10) and a blade
section (11). [examples/README.md](examples/README.md) lists them with their references and
run times, and each README opens with the other repositories it uses.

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

`tests/test_import_boundary.py` fails if library code imports any of them. The split with
anisotropic-section-model is one section at a station there, everything along the span here
(its [docs/d/D10_package_boundary.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/docs/d/D10_package_boundary.md)).
Sections are a plug-in: `onedfem.sections` defines what 1d-fem needs from a section provider
(`PROVIDER_MODULES`, and the contract version `SECTION_API`, which the provider must meet)
and imports the provider the first time a section is used.
anisotropic-section-model is the default and can be swapped with
`set_section_provider("other_package")`. The provider hands out sections in the blade
frame B (section contract 3.0), and 1d-fem converts each once to its beam axes (beam axis
x, strains `[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]`); for the maps and BeamDyn's
order see [docs/u/U10_section_stiffness_order.md](docs/u/U10_section_stiffness_order.md).

## Documentation

The manual is published at <https://samhughes-fea.github.io/1d-fem/>, built with
Sphinx from the Markdown under [docs/](docs/README.md) and the docstrings. It is four
manuals, after the shared documentation standard:

- [U, use](docs/u/index.md): the examples, every job file format and analysis setting,
  axes and DOF order, and the API reference (generated from the docstrings).
- [R, reference](docs/r/index.md): the formulation of each element, section model and
  design feature, with its proofs.
- [V, validation](docs/v/index.md): 1d-fem against Abaqus, CalculiX and closed forms.
- [D, development](docs/d/index.md): architecture, standards, releases, the roadmap, the
  bug and feature logs. To build the site locally see [D6](docs/d/D6_docs_site.md).

Changes are in [CHANGELOG.md](CHANGELOG.md).

## Testing

```bash
pip install -e ".[test]"
python -m pytest tests -q -n auto
```

CI ([.github/workflows/tests.yml](.github/workflows/tests.yml), the shared test workflow)
runs on Python 3.11 and 3.12. `tests/conftest.py` sets `FEM_FORMULATION_CACHE_STRICT_SHAPE=1`
for every test run, local or CI, so a missing Gauss `shape_functions` cache fails fast.

Smoke jobs with warping are under [`jobs/`](jobs/README_JOBS.md)
(`job_smoke_nl_eb_warp`, `job_smoke_nl_ts_warp`).


## License

MIT, see [LICENSE](LICENSE).
