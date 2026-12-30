# V · Validation

1d-fem against external solvers (Abaqus, CalculiX shells and solids) and against closed
forms (Roark, the elastica, grid convergence). The documents keyed below set out what is
compared and how; the case pages, listed after them, hold the results, each next to the
script that produces it.

| Key | Document |
|---|---|
| [V0](V0_evidence_map.md) | Validation and verification index |
| [V1](V1_benchmark_ladder.md) | Benchmark ladder standard |
| [V2](V2_abaqus_case_layout.md) | Abaqus validation directory standard |
| [V3](V3_linear_static_reference.md) | Linear static pyAbaqus reference contract |
| [V4](V4_nonlinear_static_reference.md) | Nonlinear static Abaqus reference contract |
| [V5](V5_nonlinear_static_suite.md) | Nonlinear static Abaqus validation suite |
| [V6](V6_nonlinear_tip_displacement.md) | Nonlinear static validation: tip displacement vs load contract |
| [V7](V7_eigen_reference.md) | Eigen pyAbaqus reference contract |
| [V8](V8_eigen_buckling_benchmarks.md) | Eigen and linear buckling benchmark suite |
| [V9](V9_linear_buckling_reference.md) | Linear buckling pyAbaqus reference contract |
| [V10](V10_lateral_torsional_buckling.md) | Modal buckling: lateral–torsional buckling (LTB) and warping χ — validation playbook |
| [V11](V11_nonlinear_buckling_benchmarks.md) | Nonlinear buckling benchmarks and validation status |
| [V12](V12_imperfect_column.md) | Nonlinear buckling benchmark: imperfect Euler-type column |
| [V13](V13_harmonic_reference.md) | Harmonic pyAbaqus reference contract |
| [V14](V14_harmonic_sdof.md) | Harmonic reference validation: SDOF analytical benchmark |
| [V15](V15_transient_reference.md) | Transient pyAbaqus external-reference contract |
| [V16](V16_transient_sdof.md) | Transient reference validation: SDOF Newmark benchmark |
| [V17](V17_transient_multi_dof.md) | Transient multi-DOF reference validation |
| [V18](V18_transient_rayleigh_cantilever.md) | Transient reference validation: Rayleigh-damped cantilever case |
| [V19](V19_worked_examples.md) | The worked examples: what each checks, against what |
| [V20](V20_added_mass_matrix.md) | Added mass as a full matrix over the span: checks, references and tolerances |
| [V21](V21_princeton_beam.md) | The Princeton beam: large bending and twist against measurements |
| [V22](V22_beam_partly_in_water.md) | A beam with its tip in water: frequencies against measurements |
| [V23](V23_pretwisted_axial_load.md) | Tension and centrifugal load on pretwisted thick sections: untwist against a closed form |
| [V24](V24_elastica_cantilever.md) | The large-deflection beams against the elastica of a cantilever with a dead tip force |
| [V25](V25_bend45_cantilever.md) | The corotational beams on the 45° bend cantilever: large rotation out of plane on a curved mesh |

## Validation cases

| Case | Compares |
|---|---|
| [Validation overview](/validation/README.md) | Validation visualisers: deformation, section forces and grid convergence |
| [Abaqus validation](/validation/README_VALIDATION_ABAQUS.md) | Euler-Bernoulli and Timoshenko beams against Abaqus B33 and B31 |
| [Linear static](/validation/static/README_VALIDATION_STATIC.md) | Linear static cases against Abaqus |
| [Nonlinear static](/validation/static/README_VALIDATION_NONLINEAR_STATIC.md) | Nonlinear static cases against Abaqus |
| [Eigen](/validation/eigen/README_VALIDATION_EIGEN.md) | Eigen cases against Abaqus |
| [Linear buckling](/validation/buckling/README_VALIDATION_BUCKLING.md) | Linear buckling cases against Abaqus |
| [Nonlinear buckling](/validation/nonlinear_buckling/README_VALIDATION_NONLINEAR_BUCKLING.md) | Nonlinear buckling cases against Abaqus |
| [Harmonic](/validation/harmonic/README_VALIDATION_HARMONIC.md) | Harmonic cases against Abaqus |
| [Transient](/validation/transient/README_VALIDATION_TRANSIENT.md) | Transient cases against Abaqus |
| [2D GBT box study](/validation/gbt_2d_box/study/README.md) | Where 2D GBT's torsion-distortion gap comes from: mesh, Poisson restraint and corners against CalculiX `C3D20R` on each mesh |
| [Short cantilevers with section modes](/validation/short_cantilever_modes/README.md) | Beams with and without section modes against CalculiX `C3D20` on short box cantilevers: twist near the clamp, warping, shear lag, distortion behind a rib, local frequencies |
| [Nonlinear solid box](/validation/nonlinear_solid_box/README.md) | The corotational beam against a CalculiX NLGEOM solid composite box |
| [Shell validation](/validation/abaqus/shell_validation/README.md), [CalculiX report](/validation/abaqus/shell_validation/report_calculix_linear.md) | Second-order and corotational beams against Abaqus and CalculiX shell models |
| [Blade-like sections against a prism](/verification/blade_section_prism/README.md) | The thin-walled and 2D section models of a tube and a NACA 0024 spar section against closed forms, each other and CalculiX prisms: stiffness, cap stress and interlaminar shear |
| [IEA 15 MW sections](/validation/iea15mw_sections/README.md) | The thin-walled and 2D section models on three stations of the IEA 15 MW blade |
| [Roark verification](/verification/README_ROARK_VERIFICATION.md), [derivations](/verification/roark/ROARK_DEFLECTION_ROTATION_DERIVATIONS.md) | Deflections and rotations against Roark's closed forms |

```{toctree}
:hidden:
:caption: Contracts and benchmarks

V0_evidence_map
V1_benchmark_ladder
V2_abaqus_case_layout
V3_linear_static_reference
V4_nonlinear_static_reference
V5_nonlinear_static_suite
V6_nonlinear_tip_displacement
V7_eigen_reference
V8_eigen_buckling_benchmarks
V9_linear_buckling_reference
V10_lateral_torsional_buckling
V11_nonlinear_buckling_benchmarks
V12_imperfect_column
V13_harmonic_reference
V14_harmonic_sdof
V15_transient_reference
V16_transient_sdof
V17_transient_multi_dof
V18_transient_rayleigh_cantilever
V19_worked_examples
V20_added_mass_matrix
V21_princeton_beam
V22_beam_partly_in_water
V23_pretwisted_axial_load
V24_elastica_cantilever
V25_bend45_cantilever
```

```{toctree}
:hidden:
:caption: Validation cases

/validation/README
/validation/README_VALIDATION_ABAQUS
/validation/static/README_VALIDATION_STATIC
/validation/static/README_VALIDATION_NONLINEAR_STATIC
/validation/eigen/README_VALIDATION_EIGEN
/validation/buckling/README_VALIDATION_BUCKLING
/validation/nonlinear_buckling/README_VALIDATION_NONLINEAR_BUCKLING
/validation/harmonic/README_VALIDATION_HARMONIC
/validation/transient/README_VALIDATION_TRANSIENT
/validation/gbt_2d_box/study/README
/validation/short_cantilever_modes/README
/validation/nonlinear_solid_box/README
/validation/abaqus/shell_validation/README
/validation/abaqus/shell_validation/report_calculix_linear
/verification/blade_section_prism/README
/validation/iea15mw_sections/README
```

```{toctree}
:hidden:
:caption: Verification

/verification/README_ROARK_VERIFICATION
/verification/roark/ROARK_DEFLECTION_ROTATION_DERIVATIONS
```
