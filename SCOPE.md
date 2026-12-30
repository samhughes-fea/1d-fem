# Scope

**Type: tool** ([repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)),
layer 6 of the suite: it imports laminate-constitutive-model and
anisotropic-section-model, and implicit-geometry-kernel through the optional
`geometry` extra.
**Type: tool** ([repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)), layer 6 of the suite.

`1d-fem` (the `onedfem` package) answers *what does the beam do?*: beam finite
elements in 3D for slender composite structures, driven by text job inputs.

## In scope

- Beam, bar and truss elements, from Euler-Bernoulli to geometrically exact,
  with taper, pretwist, warping and GBT distortion.
- Assembly, supports and loads; linear and nonlinear static, eigen, buckling
  (the blade as a beam, and GBT buckling along a member), harmonic and
  transient analyses; rotating structures and follower loads.
- Ply checks along the beam, envelopes of beam responses over the load cases a
  caller gives, and layup sensitivities.
- Beam models of a blade from a geometry-kernel loft, through the section provider.
- Validation against closed forms and external reference solvers.

## Out of scope

| Topic | Where it belongs |
| --- | --- |
| Blade and section geometry | [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) |
| Ply and laminate constitutive behaviour | [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) |
| One cross-section's stiffness, mass and stress recovery | [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) |
| Shell and solid models of the blade | [shell-fem](https://github.com/samhughes-fea/shell-fem) |
| Local wall buckling of one section: an optional check, with the half-wavelength scanned as a number | [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) |
| Buckling of panels and whole blades | [shell-fem](https://github.com/samhughes-fea/shell-fem) |
| Design load cases of a standard: which cases run, their site conditions and partial safety factors | the orchestrator, which hands each load case in |
