# R25 · Loads on the section's mesh

Loads applied where they act on a 2D-meshed section, for mode-basis beams (`section_load.txt`,
[U6](../u/U6_thin_walled_section_input.md)).

## Problem

`point_load.txt` and `distributed_load.txt` do work on the plane-section motions only. A mode-basis
beam ([R23](R23_generalised_mode_beam.md)) has more fields, and a real load works on those too. A
force on one web of a box distorts the box as well as twisting it. At a free end, a point load on the
six standard DOFs alone is a traction that nothing outside applies: its fields are mass-orthogonal to
the rigid motions, so a torque given that way distorts the tip.

## Definitions and assumptions

- A load is a set of forces \(f\) on the nodes of the section's mesh, in the section's axes
  \((x, y, z)\), consistent with the mesh's shape functions \(N_s\). Moments are about the section origin.
- Line loads are per metre of beam and constant along an element.
- The load keeps its direction and its place on the undeformed section.

## Derivation

The displacement is \(U = \Phi q\), so a load per length \(f\) and end loads \(f_a\) do the work

\[ \delta W = \int \delta q^T \Phi^T f \, dx + \sum_a \delta q_a^T \Phi^T f_a , \qquad
   f_e = \int N^T dx\, \Phi^T f + N(x_a)^T\, \Phi^T f_a . \]

The first six rows of \(\Phi^T f\) are the load's resultants; the others are its work on warping,
distortion and the end fields.

**Line loads.** A force \(F\) over a part of the section with area \(A_p\) is the body force \(F / A_p\):
\(f = \int_{A_p} N_s^T F / A_p \, dA\). A pressure is \(f = -\oint N_s^T p\, n \, ds\) on the picked edges, with
\(n\) out of the material, and gravity \(f = \int N_s^T \rho g \, dA\). The last two are ASM's (its R15).

**End loads.** The section forces \(F_a\) at an end have a Saint-Venant state with stresses \(\sigma(F_a)\).
Applied as the traction of that state,

\[ f_a = \int N_s^T [\sigma_{xx}, \tau_{xy}, \tau_{xz}]\, dA , \]

they leave no end effect. A load through a rigid fitting is the opposite case: hold the section's shape with
a diaphragm (`mode_basis_support.txt`) and use `point_load.txt`.

## Algorithm

1. Read the rows; pick the elements or outline edges of the section in each row's box.
2. Build \(f\) once per section and row.
3. Each loaded element adds \(\Phi^T f\) through its amplitudes to its force vector. An end load goes to
   the last element at its node.

## Implementation

- `pre_processing/parsing/section_load_parser.py`: the file.
- `pre_processing/section_loads.py`: `ElementSectionLoad`, `section_loads_per_element` and
  `end_traction_forces`.
- `LinearGeneralisedModeBeamElement3D._section_loads` and `_wall_load_vector`;
  `supports_section_load`.

## Limits

- `LinearGeneralisedModeBeamElement3D` only. Its corotational version refuses the file, because the load
  would have to turn with the section.
- The stresses are those of the basis' fields. The local stress under a concentrated load, or the bending of
  a wall under pressure, is as good as the basis.
- An open section's Saint-Venant torque is mostly a stress couple through the wall; a fitting rarely applies it so.
- Layup sensitivities under these loads are refused: weight and end tractions change with the layup.

## Verification

`tests/test_section_load.py`:

| Check | Reference | Result |
| --- | --- | --- |
| Resultants of each kind of load | closed form | round-off; the end load to 1e-6 |
| Self-weight of an 8 m box cantilever | the same weight as a line load on the plane-section motions | within 0.2 % at the tip |
| Tip torque on a 2 m box, `solid_gbt` (2 modes) | Saint-Venant stresses | 2 % of the largest stress in the last element, all of it left from the root; the same torque in `point_load.txt` is wrong by 16 times the largest stress |
| 1200 N/m down on one web, 1.2 m box cantilever, `solid_gbt` (4 modes) | 3D solid model (C3D20), `validation/short_cantilever_modes` | tip deflection -1.8 %, twist -0.3 %, distortion -2.0 % |

On the last case the `beam` basis, which has no distortion field, gives the twist 31 % too large. The
`spectral` basis (6 modes) is within 1.2 % on the distortion, 0.3 % on the twist and 3.4 % on the
deflection. The section's mesh matters: with 6 elements along each wall instead of 24 the distortion is
14 % too small.

## References

- ASM R15, *Lateral loads and body forces on the section*.
- [R23](R23_generalised_mode_beam.md) (mode-basis element), [R16](R16_thin_walled_walls.md) (wall loads of
  thin-walled sections).
