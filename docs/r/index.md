# R · Reference

The formulation of each element, section model and design feature: its assumptions,
derivation, the function that implements it, its limits and the checks that back it.
Usage is in the [U manual](../u/index.md) and the evidence in the [V manual](../v/index.md).

| Key | Document | Status |
|---|---|---|
| R0 | Notation: every symbol of the R documents, and the bibliography | Planned |
| [R1](R1_bar_truss.md) | Bar and Truss 3D formulation | |
| [R2](R2_higher_order_shear.md) | Third-order shear: Reddy and Levinson elements | |
| [R3](R3_benscoter_warping.md) | Benscoter restrained warping (`LinearBenscoterBeamElement3D`) | |
| [R4](R4_gbt_modes.md) | Cross-section modes and the GBT element | |
| [R5](R5_gbt_buckling.md) | Local, distortional and global buckling with GBT elements | |
| [R6](R6_element_frames.md) | Element frames: beams in any direction, section twist, curved and pretwisted beams | |
| [R7](R7_second_order.md) | Second-order geometric stiffness, P-delta and linear buckling | |
| [R8](R8_total_lagrangian.md) | Total Lagrangian beam formulation (geometric nonlinearity) | |
| [R9](R9_large_rotation.md) | Large-rotation beam kinematics vs Total Lagrangian (TL) | |
| [R10](R10_corotational.md) | Corotational beams on anisotropic sections (large displacement) | |
| [R11](R11_gesdb_weak_form.md) | GESDB weak form (locked reference for `GeometricallyExactShearDeformableBeam3D`) | |
| [R12](R12_geometrically_exact_beam.md) | Classical geometrically exact shear-deformable beam (planned) | |
| [R13](R13_gebt_shear.md) | Removed: `GEBTShearBeamElement3D` | |
| [R14](R14_section_analysis.md) | SectionAnalysis: section stiffness for every element | |
| [R15](R15_thin_walled_sections.md) | Thin-walled section analysis (Saint-Venant level) | |
| [R16](R16_thin_walled_walls.md) | Thin-walled section walls | |
| [R17](R17_thin_walled_stress_recovery.md) | Wall and ply stress recovery for thin-walled sections | |
| [R18](R18_solid_sections.md) | 2D section analysis (Giavotto / BECAS) | |
| [R19](R19_solid_section_mesh.md) | 2D section meshes and 3D materials | |
| [R20](R20_ply_failure.md) | Ply failure criteria | |
| [R21](R21_layup_sensitivity.md) | Sensitivities to ply angles and thicknesses | |
| [R22](R22_harmonic_frequency_domain.md) | Harmonic frequency-domain design (pointer) | |
| [R23](R23_generalised_mode_beam.md) | General mode-basis beam element for ASM's generalised section basis | Partly built |
| [R24](R24_thermal_moisture_loads.md) | Thermal and moisture loads on 2D sections | |
| [R25](R25_section_loads.md) | Loads on the section's mesh, for mode-basis beams | |
| [R26](R26_section_field_beam.md) | Beam element with its own section fields at each node | |

The R documents were written before the standard's eight-part layout (problem;
definitions and assumptions; derivation; algorithm; implementation; limits;
verification; references); each is brought to it when it is next revised.

## Proofs

Short derivations that the R documents and the docstrings cite, by element type: see
[Proofs](proofs/README.md).

```{toctree}
:hidden:
:caption: Elements

R1_bar_truss
R2_higher_order_shear
R3_benscoter_warping
R4_gbt_modes
R5_gbt_buckling
R6_element_frames
R7_second_order
R8_total_lagrangian
R9_large_rotation
R10_corotational
R11_gesdb_weak_form
R12_geometrically_exact_beam
R13_gebt_shear
R23_generalised_mode_beam
R24_thermal_moisture_loads
R25_section_loads
R26_section_field_beam
```

```{toctree}
:hidden:
:caption: Sections

R14_section_analysis
R15_thin_walled_sections
R16_thin_walled_walls
R17_thin_walled_stress_recovery
R18_solid_sections
R19_solid_section_mesh
```

```{toctree}
:hidden:
:caption: Composite design

R20_ply_failure
R21_layup_sensitivity
```

```{toctree}
:hidden:
:caption: Analyses

R22_harmonic_frequency_domain
```

```{toctree}
:hidden:
:caption: Proofs

proofs/README
proofs/euler_bernoulli/shear_force_from_constitutive
proofs/timoshenko/shear_force_from_constitutive
proofs/timoshenko/coupled_selective_integration
proofs/timoshenko/gauss_points_and_reduced_integration
proofs/levinson/README
proofs/benscoter/restrained_torsion
proofs/gbt/single_mode_cantilever
proofs/section/saint_venant_thin_walled
proofs/section/wall_condensation
```
