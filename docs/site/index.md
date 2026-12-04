# 1d-fem

Beam finite elements in 3D for slender composite structures: blades, wings and spars.
A job is a directory of text files; 1d-fem (the `onedfem` package) solves it and writes the
results, from nodal displacements down to ply stresses and failure margins at every Gauss
point.

- **Elements:** Euler-Bernoulli, Timoshenko, Levinson and Reddy, Benscoter (restrained
  warping) and GBT (cross-section distortion) beams, bars and trusses; total-Lagrangian,
  corotational and geometrically exact beams for large rotations; tapered and pretwisted
  elements.
- **Sections:** anisotropic thin-walled and 2D layered sections through the section
  provider, with wall, ply and interlaminar stress recovery.
- **Analyses:** linear and nonlinear static, eigen, linear and nonlinear buckling, P-delta,
  harmonic and linear and nonlinear transient; rotating structures and follower loads.
- **Composite design:** ply failure criteria and exact layup sensitivities.

| Start here | |
|---|---|
| [Getting started](/README.md) | Install, run a job, the job directory files |
| [User guide](user_guide.md) | Job input formats, analysis settings, axes and DOF order |
| [Theory](theory.md) | Element formulations, section models, proofs |
| [Examples](examples.md) | Worked examples with their figures and reference comparisons |
| [Validation](validation.md) | Validation against Abaqus, CalculiX and closed forms |
| [API reference](api/index.md) | Generated from the docstrings |
| [Development](development.md) | Scope, conventions, decisions, changelog |
| [Related repositories](related.md) | The geometry, laminate and section packages 1d-fem works with |

Every figure in these pages is drawn from the FEA data itself: Gauss-point values, nodal
projections and element shape-function interpolation, never smoothed curves.

```{toctree}
:hidden:
:caption: Contents

Getting started </README>
user_guide
theory
examples
validation
api/index
development
related
```
