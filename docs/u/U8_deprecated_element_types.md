# U8 · Deprecated and removed names

Names that still work with a `DeprecationWarning`, and names that are gone, with what
to use instead. The shared rule is
[API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md):
a public name warns for at least one release, naming its replacement and the release
that removes it, before it goes; a removal is listed under **Removed** in the
changelog.

## Currently deprecated

| Name | Use instead | Removed in |
|---|---|---|
| `onedfem.interfaces.blade.solid_sections.section_mesh_from_cut`, and `blade_beam_job(kind="2d")` without `section_mesher` (the section model's own mesher) | `solid_sections.section_mesh(cut, laminates, mesher)` and `blade_beam_job(..., kind="2d", section_mesher=)` with `implicit_geometry_kernel.mesh.section_solid_mesh` | once the kernel's mesher takes every blade section, not before 0.9.0 (#286) |
| `rho_fluid`, `chord` and `rotary_inertia` in `[AddedMass]`, and as arguments of `AddedMass` | `mass_per_length` and `inertia_per_length`: `rho_fluid * pi * (chord/2)**2` and `rho_fluid * pi * (chord/2)**4 / 8` for a flat plate (the second is too high for thick sections: see the limit under `[AddedMass]` in [U4](U4_analysis_settings.md)) | 0.9.0 |
| `strip_heave_added_mass_per_length`, `strip_pitch_added_inertia_per_length` (`pre_processing.element_library.added_mass`) | the same formulas, computed by the caller or by [bem](https://github.com/samhughes-fea/bem) | 0.9.0 |
| `with_curvature` (`pre_processing.element_library.section_curvature`) | `onedfem.sections.element_curvature`, the same arguments and result (the section provider's `SectionAnalysis.with_curvature`) | 0.9.0 |
| `rho_fluid` and `area` in `[Hydrostatic]`, and as arguments of `Hydrostatic` | `buoyancy_per_length`: `rho_fluid * area * \|g\|` | 0.9.0 |
| The element type `CorotationalBeamElement3D`, and the setting `corotational_tangent_mode` it reads. It is slightly too stiff under rigid rotation ([EL-009](../d/D10_bug_log.md#el-009)) | `CorotationalTimoshenkoBeamElement3D`, or `CorotationalEulerBernoulliBeamElement3D` without shear, with the same input files | not before 0.10.0 (#384) |

A row stays until the release in "Removed in" removes the name.

## Removed names

Gone in 0.8.0 (#328):

| Removed | Use instead |
|---|---|
| The frame name `public` in `section_matrix.txt` and `section_forces.txt`, now refused with an error (it warned in 0.7.0, #139) | `swapped`, the same order; or `beamdyn` for the blade frame B |
| `BucklingSimulationRunner` (`simulation_runner.buckling`) | `LinearBucklingSimulationRunner`, the same class (also `onedfem.LinearBucklingSimulationRunner`) |
| `ComputeTotalStrainEnergyPerElement` (`processing.static.results.compute_secondary.total_strain_energy`) | `ComputeIntegratedElementalResults` in `compute_tertiary/integrated_elemental_results.py`, which the static runner already uses (`tertiary_results/elemental/total_strain_energy.csv`) |

## Removed module paths

These module paths moved to `onedfem.interfaces.blade`, and the old paths, which handed
back the new modules, are gone in 0.8.0 (#326). Import from the new paths; the front
door, `onedfem`, also offers `blade_beam_job`, `blade_to_job`, `job_to_blade`, `b_to_job`,
`thin_walled_from_cut` and `write_section_mesh_2d`.

| Removed path | New path |
|---|---|
| `onedfem.pre_processing.mesh_library.blade_beam_job` | `onedfem.interfaces.blade.blade_beam_job` |
| `onedfem.pre_processing.section_integration.thin_walled.from_geometry` | `onedfem.interfaces.blade.thin_walled_sections` |
| `onedfem.pre_processing.section_integration.solid.from_geometry` | `onedfem.interfaces.blade.solid_sections` |

## Removed element type strings

Authoritative list of **public** `element_dictionary["types"]` / `element.txt` class names by lifecycle bucket. See [`JOB_INPUT_BEAM_WARPING.md`](U5_beam_warping_input.md) for the preferred baseline + `[warping]` workflow.

### Bucket A — Removed thin linear `LinearWarping*` aliases

These were thin subclasses of the baseline beam element; behaviour is unchanged using the baseline type with `[warping] = 1` (or `element_dictionary["warping"]`).

| Removed type string | Use instead |
|---------------------|-------------|
| `LinearWarpingEulerBernoulliBeamElement3D` | `LinearEulerBernoulliBeamElement3D` + `[warping]` |
| `LinearWarpingTimoshenkoBeamElement3D` | `LinearTimoshenkoBeamElement3D` + `[warping]` |
| `LinearWarpingLevinsonBeamElement3D` | `LinearLevinsonBeamElement3D` + `[warping]` |
| `LinearWarpingReddyBeamElement3D` | `LinearReddyBeamElement3D` + `[warping]` |

`ElementFactory` raises `ValueError` with a migration message if a removed string appears.

### Bucket B — Removed: nonlinear warping Euler–Bernoulli alias

TL EB with Vlasov warping is implemented in a single class: `NonlinearEulerBernoulliBeamElement3D` (14 local DOFs when `[warping]` enables the mesh).

| Removed type string | Use instead |
|---------------------|-------------|
| `NonlinearWarpingEulerBernoulliBeamElement3D` | `NonlinearEulerBernoulliBeamElement3D` + `[warping]` |

### Bucket C — Removed: nonlinear warping Timoshenko alias

TL Timoshenko with Vlasov warping is implemented in a single class: `NonlinearTimoshenkoBeamElement3D` (14 local DOFs when `[warping]` enables the mesh). The legacy dedicated stub module was deleted; there is no separate `NonlinearWarping*` factory entry.

| Removed / deregistered type string | Use instead |
|------------------------------------|-------------|
| `NonlinearWarpingTimoshenkoBeamElement3D` | `NonlinearTimoshenkoBeamElement3D` + `[warping]` |

The directory `src/onedfem/pre_processing/element_library/nonlinear/timoshenko_with_warp/` is obsolete (reserved empty); shared warping policy lives in `beam_warping.py` and the unified nonlinear Timoshenko module.

### Legacy inference in `beam_warping.py`

If `element_dictionary["warping"]` is absent, `mesh_uses_warping_dof` / `element_warping_stiffness_on` still treat any element *type* string containing `"Warping"` as enabling warping (legacy jobs). Prefer explicit `[warping]` so behaviour does not depend on substring checks. Removed public aliases above are rejected by the factory with a migration error.
