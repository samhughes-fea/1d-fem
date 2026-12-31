# R6 · Element frames: beams in any direction, section twist, curved and pretwisted beams

The linear Euler-Bernoulli, Timoshenko and Benscoter beams can lie in any direction,
carry a section twist about their axis, and be curved and pretwisted. Code:
`src/onedfem/pre_processing/element_library/element_frame.py` (geometry) and
`src/onedfem/pre_processing/element_library/framed_element.py` (the element kernels).

## Inputs

- **Node coordinates** (`grid.txt`) set each element's axis `x`, from node 1 to node 2.
- **`[twist]`** (optional last column of `element.txt`, degrees) turns the section about
  `x`, right handed. With zero twist the section's `y` axis is horizontal,
  `y = Z × x / |Z × x|`, so its `z` axis points up. For a vertical element `y = Y`.
  An element along `+X` with zero twist has the global axes, so existing jobs are
  unchanged.
- **`precurvature.txt`** (`[element_id] [k_x0] [k_y0] [k_z0]`) gives an element a constant
  reference twist rate `k_x0` and bending curvatures `k_y0`, `k_z0`, in its own axes. The
  element is then the arc of that curvature between its nodes, stress free. An optional
  fifth column `[winkler]` (0, 1, 2 or 3, default 1) chooses the curvature correction of the
  element's section: off, the first-order modifiers, a 2D section solved again on the
  curved and twisted beam, or that and a thin-walled section solved again too (see below).

### Blade terms

"Precurvature" in 1d-fem means the whole reference curvature `[k_x0, k_y0, k_z0]`. In
blade terms that is three separate things. In the axes of a blade job (`X` span, `Y`
chord towards the trailing edge, `Z` flap with the suction side positive, see
[JOB_INPUT_THIN_WALLED_SECTIONS.md](../u/U6_thin_walled_section_input.md#blade-beam-jobs-from-implicit-geometry-kernel)),
an element along the span has `y = Y` and `z = Z`, so:

| Blade term | What it is | 1d-fem quantity | How `blade_beam_job` builds it |
|---|---|---|---|
| Twist | the section's angle about the span | `[twist]` column of `element.txt` (degrees) | not used: the cuts are already twisted (section jets on the normal plane: turns the element onto the plane's basis) |
| Pretwist | the rate of twist along the span | `k_x0` (rad/m) | `precurvature.txt`, one rate per element (section jets: the Darboux vector's twist rate) |
| Prebend | out-of-plane (flapwise) curvature of the reference axis | `k_y0` (1/m); `k_y0 > 0` bends the axis towards `−Z`, the pressure side | node offsets, a chain of straight elements (section jets: also the Darboux vector, curved elements) |
| Presweep | in-plane (edgewise) curvature of the reference axis | `k_z0` (1/m); `k_z0 > 0` bends the axis towards `+Y`, the trailing edge | node offsets, a chain of straight elements (section jets: also the Darboux vector, curved elements) |

The signs follow from the frame `R(s) = R_mid exp(s [k]×)`: the axis turns as
`dx/ds = k × x`. A prebent or swept blade can be given either way: as node offsets on
straight elements (what `blade_beam_job` does from cuts), or as curved elements with `k_y0`,
`k_z0` in `precurvature.txt` (what it does from the geometry kernel's section jets:
`k = R_e^T F^T kappa`, the jet's Darboux vector `kappa` in its frame `F` turned into the
element's axes `R_e`, U6). Nodes on the curve give the same geometry in both, and
the curved elements' chords then run between those nodes.

## Straight elements in any direction

Each kernel runs in the element's own axes, and the results are rotated to global axes
with `T` (the node frame `R`, whose columns are the element axes, on each node's
translations and rotations; warping DOFs are scalars):

    K = Tᵀ K_local T,   M = Tᵀ M_local T,   F = Tᵀ F_local,   K_σ(U) = Tᵀ K_σ,local(T U) T

The cached Gauss-point operators are turned the same way (`B T`, `Tᵀ N`), so the result
pipelines get the element's own strains from global displacements, and the wall stress
recovery turns the element displacements to local axes first.

## Curved and pretwisted elements

The arc's frame is `R(s) = R_mid exp(s [k]×)` for arc length `s` from its middle. `R_mid`
puts the arc's chord along node 1 to node 2, with the section turned about the chord by
`[twist]`. The arc length follows from the chord length. For a helix of radius `R` and
helix angle `α`, with the default section orientation `y` points to the axis and
`k = [sin α cos α / R, 0, cos² α / R]`.

The element is `m = 8` straight sub-elements of its own type and section along the arc,
each in the frame at its middle. Their chain is assembled in global axes and its inner
nodes are condensed out:

    K = Kbb − Kbi Kii⁻¹ Kib

The mass and `K_σ` use the same static shapes, `Φ = [I; −Kii⁻¹ Kib]`. So the curved
element is exact for the beam theory of its type as `m` grows, it has no membrane or
shear locking, and it works for every section the straight element takes. Wall stresses
at `ξ` come from the sub-element there.

A twist rate also stretches the fibres away from the axis: a fibre at radius `r` lies on
a helix, and a change `φ'` of the twist rate stretches it by `k_x0 r² φ'`. The section
gets the coupling terms (`SectionAnalysis.with_pretwist`):

    D[ε, φ'] += k ∫ E r² dA,   D[κ_y, φ'] −= k ∫ E z r² dA,   D[κ_z, φ'] −= k ∫ E y r² dA
    D[φ', φ'] += k² ∫ E r⁴ dA

These are the extension-twist coupling of a pretwisted thin strip (Rosen 1980; Hodges 2006).
On closed and compact sections the first and the last are too large: for an isotropic section they should be
`k E (I_p − J_t)` and about `k² E W`, with `W` the integral of the squared warping rate
([bug log](../d/D10_bug_log.md#sc-007), SC-007). `[winkler] 2` below is right there, and for laminates.
The integrals use the section's `axial_points`: the wall quadrature of a thin-walled
section, or for `section.txt` inputs the rectangle with the same `A`, `I_y` and `I_z`. The
points of a `section.txt` section that is not a rectangle have wrong weights ([SC-006](../d/D10_bug_log.md#sc-006)).

The curvature also acts on the section itself: fibres on the inside of the bend are
shorter than those outside. A fibre at `(y, z)` has length `g = 1 − z k_y − y k_z` per length
of the axis and strain `a·e / g`, with `a = (1, −z, −y)` the fibre strain operator of
`(ε, κ_y, κ_z)`. Its energy per length of the axis is `½ ∫ E (a·e)² / g dA`, so the
sub-elements' sections take (`sections.element_curvature`, which calls the section provider's
`SectionAnalysis.with_curvature` from contract 3.7, with `(k_X, k_Y) = (−k_z, k_y)` in B):

    D[i, j] += ∫ E a_i a_j (1/g − 1) dA,    i, j ∈ (ε, κ_y, κ_z)

This is the Winkler-Bach curved beam. To first order it couples extension and bending by
`−k EI`; otherwise it is a `(k h)²` change, small for a slender beam. On a bar of depth
`h = R/2` under a tip moment the beam turns as Winkler-Bach's `M L / (E A e R)`
(`e` the centroid to neutral-axis distance), 1.7 % less than `M L / EI`
(`tests/test_winkler_curvature.py`; worked example 18 runs R/h from 1.5 to 20). The shear, torsion and warping terms and the mass
keep their straight-beam values. The integrals use the section's `axial_points`: the wall
quadrature of a thin-walled section, the 2D section's quadrature, or for `section.txt`
inputs a 5 × 5 Gauss rule on the rectangle with the same `A`, `I_y` and `I_z` (the
provider stores that rectangle on 3 × 3 points, which is exact for the pretwist
polynomials and is what pretwist keeps using). A curvature
that puts the centre of curvature inside the section is refused. `[winkler] 0` leaves the
correction out, so a curved element is again exactly its chain of straight sub-elements.

`[winkler] 2` asks the section provider to solve a 2D section (`section_mesh_2d.txt`)
again with the element's twist rate and curvatures as its initial curvature
(`SolidSectionAnalysis(mesh, initial_curvature=)`, contract 3.3). The provider takes the
rates in frame B, `(-k_z0, k_y0, -k_x0)`; the solved section includes the helical and
curved stretch of the warping, so thin flat walls lose stiffness as in von Kármán's pipe
bend or Bleich's curved flange when `k b^2 / t` is of order one. That loss is physical and
is not in the modifiers, so mode 2 can be much softer than mode 1 on thin-walled boxes.
Mode 2 is opt-in. Thin-walled and `section.txt` sections keep mode 1, and GBT sections
and layup sensitivities refuse it. Stresses and ply checks still use the straight 2D
analysis.

`[winkler] 3` is mode 2, and it also solves a thin-walled section again with the element's
rates (`ThinWalledSectionAnalysis(initial_curvature=)`, same rates in B). It takes the place of
`with_pretwist`, whose extension-twist coupling is too large on closed and compact sections
(SC-007: 2.46 times on a 2:1 box of 4 mm walls), so the rate is given once, by the solve. It is
opt-in too. It refuses a taper from `section_taper.txt`, since a taper of cuts in fixed axes
already carries the twisted member's turning and the solve would add it again (the fault
SC-005 is on 2D sections); GBT sections, sections with `hoop="restrained"` and layup
sensitivities; as the provider gives no Benscoter data for such a section, Benscoter
elements. Wall stresses and ply checks use the straight thin-walled analysis. The provider
solves to first order in the rates times the section size: on thin walls the second-order
part grows with `k b^2 / t`, 1.3 % of the untwist at `k b^2 / t = 0.5`
(`tests/test_winkler_thin_walled.py`).

## Loads and limits

- On a mesh with any rotated or curved element, point loads must sit on nodes. They are
  global components, located by their `x`, `y`, `z` and applied once at the node.
- Distributed loads (`distributed_load.txt`) are global components per length of the
  beam axis, sampled along global `X`: each element interpolates them at points along its
  own geometry, turns them into its axes and spreads them with its work-conjugate fields
  (Hermite for Euler-Bernoulli, linear otherwise). A curved element does this on each of
  its sub-elements before condensing. Every point of the axis must lie inside the
  samples' `X` range, so a beam must not run backwards in `X` beyond them. Samples at one
  `X` with different loads are refused ([JI-008](../d/D10_bug_log.md#ji-008)): a beam along
  `Y` or `Z` can take a uniform line load only (every sample the same).
- Wall loads (`wall_load.txt`) are section loads, built in the element's own axes (each
  sub-element's, on a curved element) and turned to global.
- GBT, Reddy and Levinson beams take frames too. GBT mode amplitudes belong to the
  section, so they map to themselves under the frame rotation. The Reddy and Levinson
  slope DOFs are held at each node as the shear strains `γ_xy`, `γ_xz` in one frame for
  the node (that of its lowest-numbered element); each element recovers its own slopes as
  `v' = γ_xy + θ_z` and `w' = γ_xz − θ_y`, so slopes stay continuous through a kink.
- The corotational beams (Euler-Bernoulli, Timoshenko, Benscoter, GBT, Reddy and
  Levinson) take rotated and twisted elements, and kinked lines of them: each element's
  frame is its undeformed frame `E_0`, so a curved, prebent or swept axis can be given as
  nodes along it, and the kinks between the straight elements carry its curvature,
  stress-free.
- They also take the whole of `precurvature.txt`, as the linear beams do:
  - **Prebend and presweep** (`k_y0`, `k_z0`, with or without `k_x0`) make the element
    the arc between its nodes, stress-free there. The corotational frame starts on the
    arc's chord, and the element's local stiffness is the linear stiffness of the arc
    between its end nodes (the 8 condensed sub-elements above, with the Winkler section),
    written in the chord frame. The third-order term `K_σ` of the local energy comes from
    the same sub-elements. At rest the element carries no force, and its tangent is the
    linear curved element's stiffness. The local deformation `p` is laid back on the arc
    for stresses: `T⁻¹ p` are the arc's end displacements without the rigid motion, and
    the sub-element at `ξ` gives the section state there. The fourth-order (Wagner) term
    is integrated on the straight chord. Like a curved linear element, a curved
    corotational one has no rotating-frame or added-mass terms.
  - **Pretwist alone** (`k_x0`) keeps one straight element, with its section frame at
    mid-length and the pretwist coupling in its section. A linear pretwisted element is
    condensed from 8 sub-elements, so a corotational blade with pretwist only needs a
    finer mesh for the same accuracy.

  Until 0.5.1 a bending curvature on a corotational element was a reference strain on its
  straight chord, so the unloaded element bent towards the curvature. It is now geometry,
  as on the linear elements.
- Bars (`supports_rotated_frame`) take rotated, straight geometry only: their kernels run
  in the element's own axes and are rotated like the beams' ([R1](R1_bar_truss.md)).
- The other elements (truss, the total and updated Lagrangian beams, the older
  `CorotationalBeamElement3D` and `GeometricallyExactShearDeformableBeam3D`) refuse
  rotated or curved geometry. They and the bar refuse a nonzero row of `precurvature.txt`. Until 0.5.1
  the file meant a reference strain on a straight element for them, so the same input
  was geometry on one element type and an initial strain on another; see
  [decision 0001](../decisions/0001-precurvature-on-frame-types-only.md). An all-zero
  row is accepted on every type.

## Checks (`tests/test_element_frames.py`)

| case | reference | result |
|---|---|---|
| Cantilever turned to any direction and twisted (EB, Timoshenko, Benscoter on a coupled channel); displacements, mass, `K_σ`, wall resultants, buckling load | the unturned beam, turned | equal to round-off |
| Quarter-circle cantilever, out-of-plane tip force: 48 straight elements, or 4 curved ones | Roark: `P R³ (π / 4EI + (3π/4 − 2) / GJ)` | within 0.2 % |
| Quarter circle, in-plane radial tip force, 4 curved elements | `π P R³ / 4EI` | within 0.5 % |
| Helical spring, 3 turns, α = 8°, 48 straight elements per turn or 8 curved | Timoshenko / Wahl: `2π n P R³ / cos α (cos² α / GJ + sin² α / EI)` | within 0.4 % |
| Pretwisted strip under tension (90° over its length) | Rosen's coupled extension and twist | within 0.1 %; it untwists |
| Curved cantilever through the job runner (`precurvature.txt`, tip point load at the node) | Roark | within 0.2 % |
| Reddy and Levinson cantilever turned and twisted (channel section) | the unturned beam, turned; slopes as shear strains | equal to round-off |
| Quarter-circle cantilever, Reddy and Levinson: 48 straight or 4 curved elements | Roark, as above | within 0.06 % |
| GBT box cantilever turned and twisted, 2 modes, through the job runner (`tests/test_frames_gbt.py`) | the unturned beam, turned; mode amplitudes unchanged | equal to round-off |
| Quarter-circle GBT box cantilever, 8 curved elements, through the job runner | 64 straight chords through the same arc points (each curved element is 8 condensed sub-elements) | equal to round-off, mode amplitudes included |
| Corotational cantilever turned and twisted (EB, Timoshenko, Benscoter), tip deflection up to 0.3 L (`tests/test_corotational_frames.py`) | the unturned path, turned | to 1e-8 L |
| Quarter circle of 48 chords under the tip moment `EI / R` (corotational EB, Timoshenko) | exact: a semicircle of radius `R / 2`, tip at `(0, R)` | within 0.2 % of `R` |
| Prebent corotational cantilever, `P L² / EI = 1`, prebend 0.04, 0.02, 0.01 L | the straight path (Bisshopp and Drucker) | the gap halves with the prebend |
| Bent, swept, twisted corotational line at rest | the linear stiffness of the same mesh | equal to round-off |
| Corotational line prebent, swept and pretwisted through `precurvature.txt`, kinked and twisted (EB, Timoshenko, Benscoter, Reddy) | at rest: no force, and the linear curved stiffness of the same mesh | equal to round-off |
| Quarter circle of 16 precurved corotational elements (`k_z0 = 1/R`) under the tip moment `EI / R` (EB, Timoshenko) | exact: a semicircle of radius `R / 2` | within 0.2 % of `R` |
| 45° bend (Bathe and Bolourchi 1979), `R = 100`, out-of-plane tip force `P R² / EI = 7.2`, 16 precurved corotational Timoshenko elements | Simo and Vu-Quoc (1986): tip at `(47.23, 15.79, 53.37)` | within 0.3 % of `R` (16 elements give `(47.07, 15.64, 53.41)`; 32 curved elements and 32 chords agree to 0.01) |
| Section strains of a precurved corotational element at small load | the linear curved element, sub-element by sub-element | within 1e-3 |
| Prebent, swept and pretwisted corotational Timoshenko job through the nonlinear runner (`tests/test_corotational_precurvature_job.py`) | the same job, linear, at small load | within 1e-4 |
| Prebent, swept, pretwisted blade with corotational Timoshenko elements through the nonlinear runner (`tests/test_blade_beam_job.py`) | the linear blade at small load | within 1.3 % (finer linear sub-elements); under a large flap load the tip runs in |
