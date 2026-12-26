# R23 · General mode-basis beam element (partly built)

**Status: partly built.** The element core (stiffness and mass) is implemented (#210); the
rest is planned. This page is the formulation agreed before any code (#208), with the section side specified in anisotropic-section-model's
[D10](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/docs/d/D10_package_boundary.md)
("Planned: the mode basis").

## Problem

ASM's generalised section model describes a section's whole linear response by a basis of
section fields: the plane-section motions, the Saint-Venant (central) fields, and decaying
eigenvectors of the section, `u = phi(x, y) e^{lambda z}`. A decaying eigenvector mixes
axial and in-plane motion in one field, and in an anisotropic section `lambda` is complex.

`LinearGBTBeamElement3D` ([R4](R4_gbt_modes.md)) cannot carry such a basis unchanged. Its
strains are `[psi6, b', b, a'', a', a]`: the distortional amplitudes `a` are cubic Hermite,
the warping `u_k` of a distortional mode is slaved to `a'`, and the in-plane Poisson warping
is slaved to the beam strains. Splitting an eigenvector into a `b` part and an `a` part, or
slaving it, would drop part of the mode. The new element carries any basis as it is, so the
beam never narrows what the section model can describe.

## Definitions and assumptions

- `Phi` (ASM's, never seen by 1d-fem): the `n` section fields on ASM's 2D mesh.
- `q(z)`: the `n` amplitudes; the section displacement is `U(z) = Phi q(z)`.
- The first six fields are the plane-section motions, so a node's DOFs are
  `[u, v, w, theta_x, theta_y, theta_z, q_7, ..., q_n]` in 1d-fem's element order
  ([U9](../u/U9_nodal_dof_layout.md)); every other field carries no plane-section motion.
- Linear elasticity, small strains; prismatic within an element (one station per element,
  as today). Pretwist, curvature and taper enter only through the section ASM solves at the
  element's local rates.

## Derivation

The 3D strain on ASM's mesh is `B_s U + B_z U'`, so the energy per unit length is a
quadratic form in the generalised strains `[q', q]`:

```{math}
\Pi = \frac12 \int_0^L
\begin{bmatrix} q' \\ q \end{bmatrix}^{\mathsf T}
\begin{bmatrix} A & B \\ B^{\mathsf T} & C \end{bmatrix}
\begin{bmatrix} q' \\ q \end{bmatrix} dz ,
\qquad A = \Phi^{\mathsf T} K_{zz} \Phi,\;
B = \Phi^{\mathsf T} K_{zs} \Phi,\;
C = \Phi^{\mathsf T} K_{ss} \Phi .
```

ASM supplies the matrix (`mode_basis.stiffness`). Its Euler-Lagrange equation is
`A q'' + (B - B^T) q' - C q = 0`, so `q = c e^{lambda z}` gives
`(lambda^2 A + lambda (B - B^T) - C) c = 0`: if `Phi` spans a set of section eigenvectors,
the projected equation has exactly their `lambda`. The element therefore converges to every
decay rate in its basis as the span mesh is refined.

Only first derivatives of `q` appear, so C0 amplitudes are conforming. There is no Hermite
interpolation and no slaving.

## Algorithm

- **Interpolation.** Two nodes, linear Lagrange amplitudes `q = N q_e`.
- **Stiffness.** `K_e = int G^T D G dz` with `G = [N'; N]`. The `q'q'` block takes a full
  rule; the terms with `q` take one point, as the Timoshenko element's shear. `A` is positive
  definite for any basis (a field that varies along `z` strains the section), and with
  `q' = 0` the energy left is `q^T C q`, zero only for rigid motion, so the element has no
  spurious zero-energy modes.
- **Mass.** `M_e = int N^T M_q N dz` (4-point rule), `M_q = Phi^T M Phi` from ASM.
- **Geometric stiffness.** The prebuckling strains `E = G U_e` at the centre give the
  section matrix `S(E) = sum_i E_i T[i]` on `[q'; q]`, `T` ASM's geometric tensor of the
  basis (`mode_basis.geometric_tensor`, `(2n)^3`, contract 3.19): `T[i]` is the geometric
  stiffness of the stresses of unit state `i`. Then `K_sigma = G^T S(E) G L` on the
  one-point rule of the stiffness. The stresses are those of the whole state, not of its
  six section forces, so warping restraint, shear lag, distortion and a restrained Poisson
  expansion of the prebuckling state all act. With the beam basis it gives the column loads
  of the Timoshenko element.
- **Supports.** A clamp is `q = 0` at the node. Warping-free, diaphragm and fork supports
  are rows `R q = 0` from ASM (`support_rows`); 1d-fem applies them by a nodal null-space
  transform `q = N_R r`, a new multi-point support in the assembly.
- **Stations.** Each section builds its own basis, so between two sections a field can
  change sign, two can swap places and a pair can turn in its plane. Where two elements on
  different sections share a node, 1d-fem turns the second section's basis to continue the
  first's with ASM's `align_mode_basis(a, b)` before the elements are built, as it walks
  `align_gbt_pair` for the GBT element. The turn `q_b = T_ab q_a` (`T_ab = blockdiag(I_6, R)`,
  `R` orthogonal) changes the basis, not its span, so each element's own model is unchanged
  and the shared amplitudes mean the same fields on both sides of the node. The number of
  fields is fixed per member so `T_ab` is square.
- **Members whose section changes.** A tapered member takes a section per element, each a
  prismatic section of the element's own station, with the bases aligned as above. The
  provider's rates of a tapered basis (`stiffness_rate`, contract 3.13) are not read: the
  span check in the verification table shows that `K + (x - x_s) K_x` on one station's basis
  is not accurate enough over a run of elements.
- **Mesh check.** ASM reports each field's decay length `1/|Re lambda|`; the element warns
  when an element at a support or point load is longer than a quarter of the shortest decay
  length kept.
- **Input.** `element_section.txt` gains `[basis]` (`beam`, `thin_gbt`, `solid_gbt`,
  `spectral`) and `[modes]` or `[decay_cut]`. Built for the 2D bases with `[modes]`.

## Implementation

Built (step 2, element core): `LinearGeneralisedModeBeamElement3D` in
`pre_processing/element_library/linear/beam/fosdt/mode_basis/`, a 2-node element with
linear amplitudes and a one-point rule on the `[q', q]` terms (stiffness) and a two-point
rule on the mass. Node DOFs are the six plane-section motions followed by the basis' other
amplitudes; the element reads `section_analysis.mode_basis` (ASM contract 3.5,
`from_solid(..., mode_basis="beam" | "solid_gbt" | "spectral")`) and refuses a section
without one, precurvature and wall loads. Job input (step 3, E2): `element_section.txt`
takes `[basis] [modes]` on 2D sections ([U6](../u/U6_thin_walled_section_input.md)), one
section per job at first, several since E3d (below); clamp (`Q*`) and warping-free supports are
prescribed displacements. Diaphragm and fork rows (E2b, `mode_basis_support.txt`,
`pre_processing/mode_basis_supports.py`): at a supported node the extra amplitudes are
turned to an orthogonal support frame `q_extra = Q z` whose last `k` coordinates are the
provider's rows (`R_extra = U S V^T`, `Q = [V_null, V_k]`); the element builds its
matrices in that frame and the held coordinates join the prescribed displacements, so
every solver sees plain held DOFs and no assembly change is needed. A fork also holds the
plane-section motions its rows involve (the in-plane rigid motions). The decay-length mesh
check warns at supports and prescribed nodes. Geometric stiffness (step 4, #267):
`linear_geometric_stiffness_matrix(U_e)` contracts the provider's geometric tensor with the
element's strains, so the element runs in linear buckling and P-delta jobs; those jobs ask
the provider for the tensor (`attach_section_analyses(geometric_stiffness=True)`, `2n`
prestress assemblies over the section mesh), other jobs leave it out, and the element
refuses a geometric stiffness without it. Sections along a member (step 4, E3d, #269):
a job's mode-basis rows may use several sections with one basis and one number of modes;
`align_mode_basis_sections` (`pre_processing/section_job.py`) visits the elements in order
and turns each section's basis to that of an earlier element sharing a node (the provider's
`align_mode_basis`, contract 3.20), elements on one section share its turned basis, and
neighbours with different numbers of fields are refused. The job keeps each turn and its
match under `mode_basis_alignment` and warns when a match falls below the provider's
`MIN_MATCH` (the bases then do not continue each other: refine the elements or change the
number of modes). Supports, the geometric tensor and the mesh check read the turned bases.
Large rotations (step 4,
E3c): `CorotationalGeneralisedModeBeamElement3D` (`corotational_section.py`,
[R10](R10_corotational.md)) puts the element under `CorotationalMixin`. The frame takes the
rigid motion out of the first six DOFs and the other amplitudes pass through as scalars.
Its local energy adds, to the linear core, the second-order terms of the section forces on
the plane-section motions (the forces are the first six rows of the basis' stiffness on
`[q'; q]`, so every field's share is in them) and ASM's `brazier` terms on all non-rigid
fields at the element's centre; a job with the element asks the provider for those terms.
The geometric tensor is not used on the load path: its cubic energy has no quartic partner
in the contract, and without it a field that turns the walls drives the hoop stretch
through the quadratic strain and softens itself (on the bent tube of the verification
table Newton failed at two thirds of the load). Local and distortional buckling are
therefore the linear element's buckling jobs', as for `CorotationalGBTBeamElement3D`.
Stresses (step 5, E4a): `post_processing/solid/element_recovery.py` hands the provider the
amplitudes `[q'; q]` of every field at the element's centre
(`point_stresses(mode_basis=, modes=)`), so `section_stresses.csv`, `interface_stresses.csv` and
`ply_failure.csv` hold the stresses of the whole basis state; a corotational element gives the
state of its local deformation.
The existing GBT, Benscoter, Timoshenko and corotational elements, their
inputs and their golden numbers stay unchanged.

## Limits

- One prismatic station per element. The first-order tilt and drift of a taper are left out
  of mode-basis beams until the provider gives a tapered basis' stiffness for fields rebuilt
  at every station (anisotropic-section-model SM-024, its #397).
- Stresses are constant along an element (the state at its centre, which the one-point rule
  sees). At a clamp they are those half an element away from it: the end field needs elements
  short against its decay length.
- Away from the ends the stresses are only as good as the basis. The solid GBT and spectral
  bases of a few modes leave a transverse stress of about 3 % of the axial one in the bent box of
  check 14, which the beam basis does not have.
- Fluid added mass and hydrostatics act on the first six DOFs only.
- The geometric tensor has `(2n)^3` entries: 4 MB at `n = 40`, 64 MB at `n = 100` per
  station; the job warns above 100 MB.

## Verification

| # | Case | Reference |
|---|---|---|
| 1 | Rigid motions and constant-strain patch, any basis | exact |
| 2 | Beam-only basis, tip loads | the Timoshenko element on ASM's 6 x 6 |
| 3 | Thin and solid GBT bases | `LinearGBTBeamElement3D` as a bound: ASM's solid GBT basis carries Poisson companions in place of GBT's slaving (`sigma_nn = 0`, `N_ss = 0`), so it is a kinematic superset and is softer or equal, not equal to 1e-10 |
| 4 | Clamped prismatic member, spectral basis | exact sum-of-exponentials solution of the projected equation; decay lengths |
| 5 | Restrained torsion of a box | the Benscoter element and its closed form |
| 6 | Shear lag in a wide-flange cantilever and a box | closed forms; C3D20; shell-fem |
| 7 | Distortion of a box with and without ribs | box closed form; C3D20 |
| 8 | Restrained in-plane warping at a clamp | C3D20 clamped strip and box |
| 9 | Frequencies of a short box with distortional modes | C3D20 |
| 10 | Local and distortional buckling of a box and a lipped channel | [R5](R5_gbt_buckling.md) benchmarks; shell-fem. Built: a column on the beam basis against the Timoshenko element (0.2 %), and a square tube buckling as four plates against the GBT element on the same 2D section (0.1 %), `tests/test_mode_basis_buckling.py` |
| 11 | Convergence with the number of fields | the same response as the decay cut shortens |
| 12 | Large rotation and Brazier flattening | `CorotationalGBTBeamElement3D`; Brazier (1927) | Built: a box cantilever bent to a tip deflection of 43 % of its length on the beam basis against `CorotationalTimoshenkoBeamElement3D` on the same 2D section (0.5 %); a tube (R/t = 50, meshed in 2D) under a tip moment on the solid GBT basis loses 1.5 ζ of its bending stiffness at ζ = 1.2 % (within 5 %), `tests/test_mode_basis_corotational.py` |
| 13 | Tapered blade stations | Timoshenko and GBT runs of the same blade | Built: a tapered box cantilever (depth changing 2 %/m, 16 elements, a section per element) against Timoshenko elements on the same sections: beam basis 0.2 %; solid GBT and spectral bases with a diaphragm at each end 0.6 % (twist 2.5 % more), and 4 to 50 times off in twist without the turn between sections, `tests/test_mode_basis_sections.py`. Span check of the taper schemes on the beam basis at 1 %/m, against Timoshenko elements on each station's tapered 6 x 6: one station basis with `K + (x - x_s) K_x` over the member 12 % (bending in the taper plane) and 2 % (torsion); a tapered basis per element 3 to 4 % and 2 %; a prismatic section per element 0.2 % |
| 14 | Section stresses and ply failure | Timoshenko element on the same 2D section; equilibrium | Built: on the beam basis the stresses of a box cantilever are the Timoshenko element's within 0.3 % of the largest and the ply exposures within 1 %; on solid GBT and spectral bases the stresses at mid-span integrate to the six section forces of the tip loads to 1e-5; the corotational state does not change under a rigid rotation, `tests/test_mode_basis_stresses.py` |

Rows 5 to 9 have a harness and solid references in
[validation/short_cantilever_modes](../../validation/short_cantilever_modes/README.md) (#212): the
same span functionals for the `C3D20` solid and every beam, today's GBT elements compared,
and a preview of this element on ASM's bases. It shows that a point load on the six standard
DOFs alone is not a physical load for a general basis (its fields are mass-orthogonal to
the rigid motions): tip loads need the load vector of their traction over every field, which
`[Section_End_Load]` of `section_load.txt` gives ([R25](R25_section_loads.md)).

Check 10 shows one thing the GBT element does not have. The square tube between forks
buckles at the GBT element's load when the prebuckling state is uniform compression. When
the forks hold the section's in-plane motion while the load is applied, the walls cannot
expand sideways at the ends, the prebuckling state carries hoop compression there, and the
load is about 18 % lower on that section. The linear buckling job applies the same supports
to both states, so it gives the lower load.

The checks along the span of ASM's basis live here: ASM's reference beams stay frozen
(its decision 0002).

## Order of work

1. This spec, with ASM's D10 spec.
2. The element core (stiffness, mass, multi-point supports) on ASM's beam, thin GBT and solid
   GBT bases; checks 1 to 3.
3. Spectral bases once ASM's spectrum lands: mesh check, checks 4 to 9 and 11.
4. Geometric stiffness, tapered members and the corotational version: checks 10, 12, 13.
5. Stresses and ply failure from ASM's recovery (E4a, check 14); thermal and moisture loads
   (E4b, [R24](R24_thermal_moisture_loads.md)); lateral, body and tip loads on every field (E4c,
   [R25](R25_section_loads.md)); layup sensitivities.

Each step pairs with an ASM contract minor (released together).
