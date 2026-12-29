# D11 · Feature log

**Audience: internal.** The curated record of features since 0.3.0, under the shared
[feature log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs).
Each entry names what was added, the theory and validation pages that cover it, and
the pull request where the changelog records one.

| ID | Feature | Theory | Validation | PR | Release |
|---|---|---|---|---|---|
| FD-001 | Winkler curvature correction of curved elements' sections | [R6](../r/R6_element_frames.md) | – | – | 0.3.0 |
| FD-002 | Limit-state results, a static result object, Gauss locations, model totals and per-element modal strain energy | – | – | – | 0.3.0 |
| FD-003 | Wall stresses at the wall elements' nodes and Gauss points | [R17](../r/R17_thin_walled_stress_recovery.md) | – | – | 0.3.0 |
| FD-004 | Element error estimate from Gauss results | – | – | – | 0.3.0 |
| FD-005 | Added mass in water as a labelled strip-heave model | – | – | – | 0.3.0 |
| FD-006 | Sections as 6 x 6 tables (`section_matrix.txt`) | [R14](../r/R14_section_analysis.md) | – | – | 0.4.0 |
| FD-007 | Ply checks under section forces from other tools, with a load-case envelope (`section_forces.txt`) | [R20](../r/R20_ply_failure.md) | – | – | 0.4.0 |
| FD-008 | Section-provider contract version (`SECTION_API`) | [R14](../r/R14_section_analysis.md) | – | – | 0.4.0 |
| FD-009 | Ply-thickness and layup sensitivities of 2D and tapered 2D sections | [R21](../r/R21_layup_sensitivity.md) | – | #90 | 0.5.0 |
| FD-010 | Geometrically nonlinear transient dynamics (HHT-alpha with Newton) | – | `examples/dynamics/10_nonlinear_dynamics/` | #104 | 0.6.0 |
| FD-011 | Loads and results in the blade frame B (`interfaces.blade.b_to_job`, `job_to_b`) | – | – | #107 | 0.6.0 |
| FD-012 | Layup sensitivities of the section-force checks | [R21](../r/R21_layup_sensitivity.md) | – | – | 0.6.0 |
| FD-013 | Strength responses (KS aggregate of ply exposures) in `layup_sensitivity.txt`, with adjoint derivatives | [R21](../r/R21_layup_sensitivity.md) | – | – | 0.6.0 |
| FD-014 | Documentation site: the U, R, V and D manuals and the generated API reference | – | – | #121 | Unreleased |
| FD-015 | Strip-heave added mass per element at the plate's mid-chord, normal to its chord (B section components) | – | – | – | Unreleased |
| FD-016 | Rotary added inertia of the strip-heave plate (`rotary_inertia`) | – | – | – | Unreleased |
| FD-017 | Weight and buoyancy prestress for eigen jobs (`[Hydrostatic]`) | – | – | – | Unreleased |
| FD-018 | Arc-length continuation through limit points (Crisfield, bordered corrector) for nonlinear buckling jobs | [U13](../u/U13_nonlinear_buckling.md) | [V11](../v/V11_nonlinear_buckling_benchmarks.md) | #197 | Unreleased |
| FD-019 | Bars in any direction (`supports_rotated_frame`): pin-jointed space trusses | [R1](../r/R1_bar_truss.md) | `tests/test_bar_rotated.py` | #205 | Unreleased |
| FD-020 | General mode-basis beam element, core: stiffness and mass on any ASM mode basis (`LinearGeneralisedModeBeamElement3D`) | [R23](../r/R23_generalised_mode_beam.md) | `tests/test_mode_basis_element.py` | #211 | Unreleased |
| FD-021 | Mode-basis beams from job files: `[basis] [modes]` in `element_section.txt` (beam, solid GBT, spectral) | [R23](../r/R23_generalised_mode_beam.md), [U6](../u/U6_thin_walled_section_input.md) | `tests/test_mode_basis_job.py` | #234 | Unreleased |
| FD-022 | Blade beam jobs with one laminate per wall segment from the geometry kernel's layer extents (`blade_beam_job(..., laminate_for=, layers_for=)`) | [U6](../u/U6_thin_walled_section_input.md) | `tests/test_blade_beam_job.py` | #223 | Unreleased |
| FD-023 | Diaphragm and fork supports of mode-basis beams (`mode_basis_support.txt`, support frames) and the decay-length mesh check | [R23](../r/R23_generalised_mode_beam.md), [U6](../u/U6_thin_walled_section_input.md) | `tests/test_mode_basis_job.py` | #237 | Unreleased |
| FD-024 | Blade beam jobs from the geometry kernel's section jets: stations by arc length, pretwist and initial curvature from the Darboux vector, sections on the field, `z` or normal plane (`blade_beam_job(..., probe=, axis=, plane=)`) | [R6](../r/R6_element_frames.md), [U6](../u/U6_thin_walled_section_input.md) | `tests/test_blade_beam_job_jets.py` | #245 | Unreleased |
| FD-025 | Beam jobs on thin-walled sections that deform in their own plane (`hoop="deformable"`, the default) | [R15](../r/R15_thin_walled_sections.md), [R17](../r/R17_thin_walled_stress_recovery.md) | `tests/test_thin_walled_stress_recovery.py`, `tests/test_third_order_shear.py` | #266 | Unreleased |
| FD-026 | Geometric stiffness of the mode-basis element from the provider's geometric tensor: linear buckling and P-delta jobs on any basis (`LinearGeneralisedModeBeamElement3D.linear_geometric_stiffness_matrix`, `attach_section_analyses(geometric_stiffness=)`) | [R23](../r/R23_generalised_mode_beam.md) | `tests/test_mode_basis_buckling.py` | #268 | Unreleased |
| FD-027 | Mode-basis beams on more than one section: each section's basis turned to continue its neighbour's (`align_mode_basis_sections`), so a tapered member runs with a section per element | [R23](../r/R23_generalised_mode_beam.md), [U6](../u/U6_thin_walled_section_input.md) | `tests/test_mode_basis_sections.py` | #270 | Unreleased |
| FD-028 | GBT elements on sections that change shape along them (`[Section_Taper_GBT]` in `section_taper.txt`): bending, shear and torsion load the distortional modes | [R4](../r/R4_gbt_modes.md), [U6](../u/U6_thin_walled_section_input.md) | `tests/test_section_taper.py`, `validation/short_cantilever_modes` | #276 | Unreleased |
| FD-029 | Blade beam jobs of GBT elements on sections that change shape (`blade_beam_job(..., taper="shape", walls_around=)`) | [R4](../r/R4_gbt_modes.md), [U6](../u/U6_thin_walled_section_input.md) | `tests/test_blade_beam_job.py` | #278 | Unreleased |
| FD-030 | Corotational mode-basis beam: large rotations and Brazier flattening on any ASM mode basis (`CorotationalGeneralisedModeBeamElement3D`) | [R23](../r/R23_generalised_mode_beam.md), [R10](../r/R10_corotational.md) | `tests/test_mode_basis_corotational.py` | #275 | Unreleased |
| FD-031 | Where the walls of a thin-walled section end (`[Section_Junctions]`, `blade_beam_job(junctions=)`) | [R15](../r/R15_thin_walled_sections.md), [U6](../u/U6_thin_walled_section_input.md) | `tests/test_section_job.py`, `tests/test_blade_beam_job.py` | #283 | Unreleased |
| FD-032 | Section stresses and ply failure of mode-basis beams, from the amplitudes of every field of the basis (`element_recovery_state`) | [R23](../r/R23_generalised_mode_beam.md), [R18](../r/R18_solid_sections.md) | `tests/test_mode_basis_stresses.py` | #287 | Unreleased |
| FD-033 | Thermal and moisture loads on beams with 2D sections (`thermal_load.txt`), residual stresses in the ply stresses and ply failure | [R24](../r/R24_thermal_moisture_loads.md) | `tests/test_thermal_load.py` | #291 | Unreleased |
| FD-034 | Loads on the section's mesh of mode-basis beams (`section_load.txt`): force on part of the section, pressure, self-weight, end loads as Saint-Venant tractions | [R25](../r/R25_section_loads.md) | `tests/test_section_load.py` | #294 | Unreleased |
| FD-035 | Ply-thickness sensitivities that keep the outer mould line of skins and caps (`[Laminate_Fixed_Surface]` in `laminate.txt`, written by `blade_beam_job`) | [R21](../r/R21_layup_sensitivity.md), [U6](../u/U6_thin_walled_section_input.md) | `tests/test_blade_beam_job.py`, `tests/test_layup_sensitivity.py` | #348 | Unreleased |
| FD-036 | Added mass in water as a full matrix over stations along the span (`[AddedMass] model = matrix`), from the caller's finite-plate matrices | [U4](../u/U4_analysis_settings.md) | [V20](../v/V20_added_mass_matrix.md), `tests/test_added_mass_matrix.py` | #356 | Unreleased |
| FD-037 | Edgewise added mass with the matrix model (`edgewise_mass_per_length`, values at `edgewise_span_m`), element by element along the chord | [U4](../u/U4_analysis_settings.md) | [V20](../v/V20_added_mass_matrix.md), `tests/test_added_mass_matrix.py`; code to code against shell-fem PR 245 (in review, not in CI; mode 3 gap not explained) | #368 | Unreleased |
| FD-038 | Cell shear-flow modes of GBT beams on thin-walled sections with more than one cell: `[cell_modes]` in `element_section.txt`, `blade_beam_job(gbt_cell_modes=True)`; the provider's modes (contract 3.26) | [U6](../u/U6_thin_walled_section_input.md) | `tests/test_gbt_cell_modes.py` | #315 | Unreleased |

Earlier features, in 0.1.0 and 0.2.0, are in the [changelog](../../CHANGELOG.md).
