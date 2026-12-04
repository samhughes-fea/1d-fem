# Validation and verification

Validation compares 1d-fem with external solvers (Abaqus, CalculiX shells and solids) and
verification with closed forms (Roark, the elastica, grid convergence).

```{toctree}
:maxdepth: 1
:caption: Overview

/docs/validation_index
/docs/conventions/BENCHMARK_LADDER_STANDARD
```

```{toctree}
:maxdepth: 1
:caption: Validation

/validation/README
/validation/README_VALIDATION_ABAQUS
/validation/static/README_VALIDATION_STATIC
/validation/static/README_VALIDATION_NONLINEAR_STATIC
/validation/eigen/README_VALIDATION_EIGEN
/validation/buckling/README_VALIDATION_BUCKLING
/validation/nonlinear_buckling/README_VALIDATION_NONLINEAR_BUCKLING
/validation/harmonic/README_VALIDATION_HARMONIC
/validation/transient/README_VALIDATION_TRANSIENT
/validation/nonlinear_solid_box/README
/validation/abaqus/shell_validation/README
/validation/abaqus/shell_validation/report_calculix_linear
/validation/iea15mw_sections/README
/validation/iea15mw_sections/report
```

```{toctree}
:maxdepth: 1
:caption: Verification

/verification/README_ROARK_VERIFICATION
/verification/roark/ROARK_DEFLECTION_ROTATION_DERIVATIONS
```

```{toctree}
:maxdepth: 1
:caption: Reference contracts and benchmarks

/docs/conventions/ABAQUS_VALIDATION_DIRECTORY_STANDARD
/docs/conventions/LINEAR_STATIC_PYABAQUS_REFERENCE_CONTRACT
/docs/conventions/NONLINEAR_STATIC_ABAQUS_REFERENCE_CONTRACT
/docs/conventions/NONLINEAR_STATIC_ABAQUS_VALIDATION_SUITE
/docs/conventions/NONLINEAR_STATIC_TIP_DISPLACEMENT_CONTRACT
/docs/conventions/EIGEN_PYABAQUS_REFERENCE_CONTRACT
/docs/conventions/EIGEN_AND_LINEAR_BUCKLING_BENCHMARKS
/docs/conventions/LINEAR_BUCKLING_PYABAQUS_REFERENCE_CONTRACT
/docs/conventions/MODAL_BUCKLING_LTB_VALIDATION
/docs/conventions/NONLINEAR_BUCKLING_BENCHMARKS
/docs/conventions/NONLINEAR_BUCKLING_IMPERFECT_COLUMN_BENCHMARK
/docs/conventions/HARMONIC_PYABAQUS_REFERENCE_CONTRACT
/docs/conventions/HARMONIC_SDOF_REFERENCE_VALIDATION
/docs/conventions/TRANSIENT_PYABAQUS_EXTERNAL_REFERENCE_CONTRACT
/docs/conventions/TRANSIENT_SDOF_REFERENCE_VALIDATION
/docs/conventions/TRANSIENT_MULTI_DOF_REFERENCE_VALIDATION
/docs/conventions/TRANSIENT_RAYLEIGH_CANTILEVER_REFERENCE_VALIDATION
```
