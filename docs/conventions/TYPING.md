# Typing

mypy (pinned in `requirements/lint.txt`) checks `src/onedfem` in the CI `lint` job;
run `mypy` from the repository root. Levels are those of the shared
[typing standard](standard/typing.md).

| Level | mypy settings | Modules |
|-------|---------------|---------|
| 3, strict | `disallow_untyped_defs`, `disallow_incomplete_defs`, `check_untyped_defs` | none yet |
| 2, checked bodies | `check_untyped_defs`, `warn_unused_ignores` | none yet |
| 1, default | annotated functions only | every module not in the baseline |

mypy checks as Python 3.12 (`python_version` in `pyproject.toml`): with 3.11,
NumPy 2.5's stubs reject `ndarray.min()` with no arguments. The section provider
(anisotropic-section-model, laminate-constitutive-model) and the geometry kernel are
read as `Any` (`follow_imports = "skip"`), so the result does not depend on which
versions are installed; the CI job installs only NumPy. Libraries that ship stubs
(Matplotlib) are still read when installed, so keep calls into them typed.

Section types come from the provider at run time and `tests/test_repo_boundaries.py`
forbids importing them, even for type checkers. The modules that annotate with them
(the same ones ruff exempts from F821) skip `name-defined` and `valid-type`.

## Baseline

These modules had errors when typechecking started and are exempt
(`ignore_errors` in `pyproject.toml`). The common errors: mixins that use attributes
of the class they are mixed into (give the mixins a `Protocol` for `self`), shape
function and strain-displacement operators that set private attributes outside
`__init__`, parameters annotated `Sequence[float]` that receive or are reassigned
arrays (annotate `npt.ArrayLike` and give the array its own name), and `Optional`
values used without a check. A module leaves the list in the pull request that makes
it pass.

- `onedfem.interfaces.blade.blade_beam_job`
- `onedfem.post_processing.failure.ply_failure`
- `onedfem.post_processing.failure.section_force_checks`
- `onedfem.post_processing.graphical_visualisers.figure_style` (passes without Matplotlib installed; with it, Matplotlib's stubs reject untyped style dicts)
- `onedfem.post_processing.graphical_visualisers.beam_field_sampling`
- `onedfem.post_processing.graphical_visualisers.primary_visualisers.deformation.deformation_visualisation`
- `onedfem.post_processing.graphical_visualisers.primary_visualisers.load.load_visualisation`
- `onedfem.post_processing.graphical_visualisers.resolution_plotting_utils`
- `onedfem.post_processing.graphical_visualisers.secondary_visualisers.energy_density.energy_density_visualisation`
- `onedfem.post_processing.graphical_visualisers.secondary_visualisers.strain.strain_visualisation`
- `onedfem.post_processing.graphical_visualisers.secondary_visualisers.stress.stress_tensor_visualisation`
- `onedfem.post_processing.graphical_visualisers.tertiary_visualisers.integrated_section_forces.integrated_section_forces_visualisation`
- `onedfem.post_processing.graphical_visualisers.tertiary_visualisers.mohrs_circle_3d.mohrs_circle_3d_visualisation`
- `onedfem.post_processing.graphical_visualisers.tertiary_visualisers.principal_stress.principal_stress_visualisation`
- `onedfem.post_processing.graphical_visualisers.tertiary_visualisers.section_forces.section_forces_visualisation`
- `onedfem.post_processing.graphical_visualisers.tertiary_visualisers.total_strain_energy.total_strain_energy_visualisation`
- `onedfem.post_processing.sensitivity.layup_sensitivity`
- `onedfem.post_processing.thin_walled.element_recovery`
- `onedfem.pre_processing.element_library.base_logger_operator`
- `onedfem.pre_processing.element_library.element_1D_base`
- `onedfem.pre_processing.element_library.element_frame`
- `onedfem.pre_processing.element_library.framed_element`
- `onedfem.pre_processing.element_library.linear.bar.utilities.B_matrix`
- `onedfem.pre_processing.element_library.linear.bar.utilities.shape_functions`
- `onedfem.pre_processing.element_library.linear.beam.fosdt.benscoter.utilities.B_matrix`
- `onedfem.pre_processing.element_library.linear.beam.fosdt.gbt.utilities.B_matrix`
- `onedfem.pre_processing.element_library.linear.beam.fosdt.timoshenko.utilities.B_matrix`
- `onedfem.pre_processing.element_library.linear.beam.fosdt.timoshenko.utilities.shape_functions`
- `onedfem.pre_processing.element_library.linear.beam.second_order`
- `onedfem.pre_processing.element_library.linear.beam.zosdt.euler_bernoulli.linear_euler_bernoulli_3D`
- `onedfem.pre_processing.element_library.linear.beam.zosdt.euler_bernoulli.utilities.B_matrix`
- `onedfem.pre_processing.element_library.linear.beam.zosdt.euler_bernoulli.utilities.shape_functions`
- `onedfem.pre_processing.element_library.linear.truss.utilities.B_matrix`
- `onedfem.pre_processing.element_library.linear.truss.utilities.shape_functions`
- `onedfem.pre_processing.element_library.nonlinear.euler_bernoulli.updated_lagrangian.utilities.current_chord`
- `onedfem.pre_processing.element_library.nonlinear.large_rotations.corotational.corotational_3D`
- `onedfem.pre_processing.element_library.nonlinear.large_rotations.corotational.corotational_section`
- `onedfem.pre_processing.element_library.utilities`
- `onedfem.pre_processing.mesh_library.benchmark_generation`
- `onedfem.pre_processing.mesh_library.job_generation`
- `onedfem.pre_processing.mesh_library.reduced_blade_beam`
- `onedfem.pre_processing.parsing.element_parser`
- `onedfem.pre_processing.parsing.section_matrix_parser`
- `onedfem.pre_processing.parsing.section_taper_parser`
- `onedfem.pre_processing.parsing.wall_load_parser`
- `onedfem.pre_processing.section_job`
- `onedfem.processing.common.nonlinear_equilibrium`
- `onedfem.processing.dynamic.assembly`
- `onedfem.processing.eigen.rotating_frame`
- `onedfem.processing.eigen.smallest_generalized_eigenpairs`
- `onedfem.processing.harmonic.frequency_response`
- `onedfem.processing.harmonic.operations.assemble_harmonic_load_vector`
- `onedfem.processing.static.diagnostics.linear_static_diagnostic`
- `onedfem.processing.static.diagnostics.runtime_monitor_telemetry`
- `onedfem.processing.static.operations.assembly`
- `onedfem.processing.static.operations.condensation`
- `onedfem.processing.static.operations.modification`
- `onedfem.processing.static.operations.reconstruction`
- `onedfem.processing.static.operations.solver`
- `onedfem.processing.static.results.compute_secondary.nodal_result_projector`
- `onedfem.processing.static.results.compute_secondary.secondary_results_orchestrator`
- `onedfem.processing.static.results.containers.formulation_results`
- `onedfem.processing.static.results.save_formulation_container`
- `onedfem.simulation_runner.buckling.nonlinear_buckling_simulation`
- `onedfem.simulation_runner.harmonic.harmonic_simulation`
- `onedfem.simulation_runner.spectral.vibration_buckling_backend`
- `onedfem.simulation_runner.static.linear_static_simulation`
- `onedfem.simulation_runner.static.nonlinear_static_simulation`
- `onedfem.simulation_runner.transient.dynamic_simulation`

## Next

1. Empty the baseline, starting with the element operators in
   `pre_processing.element_library` (20 modules, one pattern).
2. Then `pre_processing` and `processing` to level 2.
