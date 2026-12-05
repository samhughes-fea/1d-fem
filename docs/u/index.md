# U · Use

How to install 1d-fem, run a job and read its results: the examples, every job file
format and analysis setting, the axes and DOF order, and the API reference. The theory
behind each element is in the [R manual](../r/index.md); the evidence that the results are
right is in the [V manual](../v/index.md).

| Key | Document |
|---|---|
| [U1](/README.md) | Getting started: install, run a job, the job directory files |
| [U2](U2_examples.md) | Examples |
| [U3](U3_related_packages.md) | Related repositories |

## Job input and analysis settings

| Key | Document |
|---|---|
| [U4](U4_analysis_settings.md) | Simulation settings taxonomy (§1–§5) |
| [U5](U5_beam_warping_input.md) | Job input: beam elements, Vlasov warping, and `section.txt` |
| [U6](U6_thin_walled_section_input.md) | Job input: thin-walled anisotropic sections |
| [U7](U7_follower_load_input.md) | Job input: follower loads (`follower_load.txt`) |
| [U8](U8_deprecated_element_types.md) | Deprecated and removed names: the "Currently deprecated" table, moved paths, removed element types |

## Axes and order

| Key | Document |
|---|---|
| [U9](U9_nodal_dof_layout.md) | Nodal DOF layout |
| [U10](U10_section_stiffness_order.md) | Section stiffness order and BeamDyn |
| [U11](U11_shear_correction.md) | Beam shear correction (\(\kappa\)) and thin-walled sections |

## Analyses

| Key | Document |
|---|---|
| [U12](U12_harmonic_analysis.md) | Harmonic analysis (§4) — frequency-domain design |
| [U13](U13_nonlinear_buckling.md) | Nonlinear buckling continuation (MVP contract) |
| [U14](U14_nonlinear_buckling_runner.md) | Nonlinear buckling runner (MVP) |
| [U15](U15_nonlinear_prestress_buckling.md) | Design note: nonlinear prestress for linear buckling |
| [U16](U16_legacy_input_migration.md) | Migration: legacy modal input and runner names |

## API reference

The [API reference](api/index.md) is generated from the docstrings at each build.

```{toctree}
:hidden:
:caption: Getting started

U1 · Getting started </README>
U2_examples
U3_related_packages
```

```{toctree}
:hidden:
:caption: Job input and settings

U4_analysis_settings
U5_beam_warping_input
U6_thin_walled_section_input
U7_follower_load_input
U8_deprecated_element_types
```

```{toctree}
:hidden:
:caption: Axes and order

U9_nodal_dof_layout
U10_section_stiffness_order
U11_shear_correction
```

```{toctree}
:hidden:
:caption: Analyses

U12_harmonic_analysis
U13_nonlinear_buckling
U14_nonlinear_buckling_runner
U15_nonlinear_prestress_buckling
U16_legacy_input_migration
```

```{toctree}
:hidden:
:caption: API reference

api/index
```
