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

The documentation is four manuals, after the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md).
A page is cited by its key, [R14], and an equation by its number, (R14.3).

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} U · Use
:link: u/index
:link-type: doc

Install, run a job, the examples, every job file format and analysis setting, axes and
DOF order, and the API reference.
:::

:::{grid-item-card} R · Reference
:link: r/index
:link-type: doc

The formulation of each element, section model and design feature, with its proofs.
:::

:::{grid-item-card} V · Validation
:link: v/index
:link-type: doc

1d-fem against Abaqus, CalculiX and closed forms: the reference contracts, the
benchmark ladder and every validation and verification case.
:::

:::{grid-item-card} Worked examples
:link: examples/index
:link-type: doc

Eleven examples in five groups, from a composite box spar to a blade section, each with
the repositories it uses and its check against a reference.
:::

:::{grid-item-card} D · Development
:link: d/index
:link-type: doc

Architecture, coding and testing standards, releases, this site, the roadmap, the bug
and feature logs and the tracker.
:::
::::

Every figure in these pages is drawn from the FEA data itself: Gauss-point values, nodal
projections and element shape-function interpolation, never smoothed curves.

```{toctree}
:hidden:
:caption: Manuals

U · Use <u/index>
R · Reference <r/index>
V · Validation <v/index>
D · Development <d/index>
```

```{toctree}
:hidden:
:caption: Worked examples

Worked examples <examples/index>
```
