# Worked examples

Each worked example is a script under [examples/](/examples/README.md) that writes its
jobs, runs them, compares the results with a reference and draws its figures. Its page,
listed below, is the example's own README: it opens with the **Repositories used** table
(which other repositories it needs, in what role and at which version), then the model,
the results against the reference and the figures. What each example checks, and against
what, is collected in [V19](../v/V19_worked_examples.md).

| Group | # | Example | Reference | Repositories besides 1d-fem |
|---|---|---|---|---|
| Beam theory | 12 | [A thick orthotropic beam](/examples/beam_theory/12_thick_beam/README.md) | Pagano's elasticity solution; each theory's own closed form | none |
| | 13 | [One job at every level of resolution](/examples/beam_theory/13_resolution_levels/README.md) | unit-load integral; statics; classical laminate theory by hand | ASM, LCM |
| | 14 | [A coupled 6 × 6 stiffness table](/examples/beam_theory/14_coupled_stiffness_input/README.md) | unit-load integral of the coupled beam; Maxwell-Betti | ASM, LCM |
| | 15 | [A space truss of bars](/examples/beam_theory/15_space_truss/README.md) | method of joints; virtual work | none |
| Thin-walled composite beams | 01 | [Composite box spar](/examples/thin_walled/01_box_spar/README.md) | Saint-Venant beam; Bredt-Batho | ASM, LCM |
| | 02 | [Three-cell blade section](/examples/thin_walled/02_three_cell_blade/README.md) | Saint-Venant beam; multi-cell Bredt-Batho | ASM, LCM, IGK |
| | 03 | [Ply failure margins](/examples/thin_walled/03_ply_failure/README.md) | thin-walled against 2D sections | ASM, LCM |
| | 04 | [Layup sensitivities](/examples/thin_walled/04_layup_sensitivity/README.md) | central differences | ASM, LCM |
| Buckling | 05 | [Channel buckling and P-delta](/examples/buckling/05_channel_buckling/README.md) | Timoshenko and Gere; secant formula | ASM, LCM |
| | 06 | [GBT buckling of a lipped channel](/examples/buckling/06_gbt_buckling/README.md) | finite strip | ASM, LCM |
| | 19 | [An imperfect column](/examples/buckling/19_imperfect_column/README.md) | Euler; extensible elastica by shooting; Southwell plot | none |
| Large rotation | 07 | [Large twist with restrained warping](/examples/large_rotation/07_large_twist/README.md) | nonlinear Vlasov, also as the limit of GBT | ASM, LCM |
| | 08 | [Follower loads](/examples/large_rotation/08_follower_loads/README.md) | elastica | none |
| | 20 | [The 45-degree bend](/examples/large_rotation/20_curved_cantilever_45/README.md) | Cosserat rod by shooting; ten published solutions | none |
| | 21 | [Rolling a cantilever into a circle](/examples/large_rotation/21_roll_up_cantilever/README.md) | exact circular arcs under end moment | none |
| | 22 | [Snap-through of a toggle frame](/examples/large_rotation/22_snap_through/README.md) | extensible Kirchhoff rod by shooting | none |
| Dynamics | 09 | [Rotating beams](/examples/dynamics/09_rotating_beam/README.md) | Hodges and Rutkowski; exact whirl; Ritz of a coupled rotating box | ASM, LCM |
| | 10 | [Nonlinear transient dynamics](/examples/dynamics/10_nonlinear_dynamics/README.md) | rigid pendulum; elastica; discrete elastic rod | none |
| | 23 | [Coupled bending-torsion modes](/examples/dynamics/23_coupled_modes/README.md) | exact coupled solution | none |
| | 24 | [Harmonic response](/examples/dynamics/24_harmonic_response/README.md) | exact complex wavenumber; exact modal sum | none |
| | 25 | [Linear transient response](/examples/dynamics/25_linear_transient/README.md) | exact damped modal solution | none |
| | 26 | [A beam in water](/examples/dynamics/26_beam_in_water/README.md) | strip theory; exact column | none |
| Geometry | 16 | [Tapered composite box](/examples/geometry/16_tapered_box/README.md) | tapered unit-load integral; Resal; central differences | ASM, LCM |
| | 17 | [Pretwisted beam](/examples/geometry/17_pretwisted_beam/README.md) | twisted unit-load integral; MacNeal and Harder; Rayleigh-Ritz; Rosen | none |
| | 18 | [Curved beams](/examples/geometry/18_curved_beam/README.md) | Winkler-Bach; Castigliano | none |
| Design | 27 | [Ply checks over load cases and their envelope](/examples/design/27_load_case_envelopes/README.md) | each case's own ply check; the envelope by hand; finite differences | ASM, LCM |
| | 28 | [Sizing ply thicknesses to a first-ply-failure target](/examples/design/28_strength_driven_layup/README.md) | finite differences; the KS bound | ASM, LCM |
| Blades | 11 | [2D section stresses of a blade section](/examples/blade/11_blade_section_2d/README.md) | CalculiX `C3D20` prism | ASM, LCM, IGK, the blade database |
| | 29 | [The IEA 15 MW blade as a beam, built ply by ply](/examples/blade/29_iea15_blade_beam/README.md) | the windIO file's published beam properties | ASM, LCM, IGK, plybook, the blade database |
| | 30 | [Ply failure along the IEA 15 MW blade at rated wind](/examples/blade/30_iea15_blade_ply_failure/README.md) | statics of the applied load; classical laminated-beam theory by hand | ASM, LCM, IGK, plybook, the blade database |

ASM is anisotropic-section-model, LCM laminate-constitutive-model and IGK
implicit-geometry-kernel. The shared code the examples use is described in
[examples/_shared](/examples/_shared/README.md).

```{toctree}
:hidden:
:caption: Beam theory

/examples/beam_theory/12_thick_beam/README
/examples/beam_theory/13_resolution_levels/README
/examples/beam_theory/14_coupled_stiffness_input/README
/examples/beam_theory/15_space_truss/README
```

```{toctree}
:hidden:
:caption: Thin-walled composite beams

/examples/thin_walled/01_box_spar/README
/examples/thin_walled/02_three_cell_blade/README
/examples/thin_walled/03_ply_failure/README
/examples/thin_walled/04_layup_sensitivity/README
```

```{toctree}
:hidden:
:caption: Buckling

/examples/buckling/05_channel_buckling/README
/examples/buckling/06_gbt_buckling/README
/examples/buckling/19_imperfect_column/README
```

```{toctree}
:hidden:
:caption: Large rotation

/examples/large_rotation/07_large_twist/README
/examples/large_rotation/08_follower_loads/README
/examples/large_rotation/20_curved_cantilever_45/README
/examples/large_rotation/21_roll_up_cantilever/README
/examples/large_rotation/22_snap_through/README
```

```{toctree}
:hidden:
:caption: Dynamics

/examples/dynamics/09_rotating_beam/README
/examples/dynamics/10_nonlinear_dynamics/README
/examples/dynamics/23_coupled_modes/README
/examples/dynamics/24_harmonic_response/README
/examples/dynamics/25_linear_transient/README
/examples/dynamics/26_beam_in_water/README
```

```{toctree}
:hidden:
:caption: Geometry

/examples/geometry/16_tapered_box/README
/examples/geometry/17_pretwisted_beam/README
/examples/geometry/18_curved_beam/README
```

```{toctree}
:hidden:
:caption: Design

/examples/design/27_load_case_envelopes/README
/examples/design/28_strength_driven_layup/README
```

```{toctree}
:hidden:
:caption: Blades

/examples/blade/11_blade_section_2d/README
/examples/blade/29_iea15_blade_beam/README
/examples/blade/30_iea15_blade_ply_failure/README
```

```{toctree}
:hidden:
:caption: About the examples

/examples/README
/examples/_shared/README
```
