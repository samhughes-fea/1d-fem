# R26 · Beam element with its own section fields at each node (element core built)

**Status: element core built** (#344): stiffness, mass and loads on the section's mesh. No job input yet.

## Problem

The mode-basis element ([R23](R23_generalised_mode_beam.md)) interpolates the amplitudes `q` of one basis per
element. Where the section changes along the member each section has its own basis, so neighbouring bases have to
be aligned, keep one number of fields and leave out the taper. This element interpolates the section's
displacement instead, so nothing is aligned and the taper is in the station's operators.

## Definitions and assumptions

- `U(x)`: the displacement of the section's `N` nodal unknowns, on corresponding section meshes: unknown `i` is
  the same material point all along the element.
- Station operators from the section provider (`SectionOperators`), never assembled here: the energy per unit
  length is `1/2 [U'; U]^T [[K_xx, K_xs], [K_xs^T, K_ss]] [U'; U]`, with `U'` at fixed material point. On a
  tapered member they hold the drift of the material points and the tilt of the plies.
- `Phi_i`, `(N, n_i)`: the fields kept at node `i`. The first six are the section's rigid motions
  `[u, v, w, theta_x, theta_y, theta_z]` on that node's own mesh. The others are free.
- Linear elasticity, small displacements, straight member.

## Derivation

Keep `U_i = Phi_i c_i` at the nodes and interpolate `U` linearly. At the element's middle

```{math}
U' = d\,c_e,\quad d = \tfrac1L[-\Phi_1,\ \Phi_2], \qquad U = m\,c_e,\quad m = \tfrac12[\Phi_1,\ \Phi_2],
```

```{math}
K_e = L\,\big(d^{\mathsf T}K_{xx}d + d^{\mathsf T}K_{xs}m + m^{\mathsf T}K_{xs}^{\mathsf T}d + m^{\mathsf T}K_{ss}m\big).
```

This is the Galerkin reduction of the beam that keeps every nodal unknown, on the same elements. It follows that

- the fields of two nodes may differ in sign, order and number;
- mixing a node's fields among themselves changes nothing;
- adding fields can only raise the strain energy under given loads, towards the unreduced beam's. No such bound
  holds for a single displacement or stress.

**Rigid motions.** A rotation gives `U_i = P_i c`, with `P_i` on that end's own nodes. Its strain vanishes exactly
when the station lies on the straight lines between corresponding nodes: positions `(y_1 + y_2)/2` and rates
`(y_2 - y_1)/L`. A station cut from the member's true middle section is off by second order in `L` wherever the
section changes nonlinearly, which acts as a weak spring. The element measures the energy of the six rigid motions
and refuses a station above `RIGID_TOLERANCE`.

## Algorithm

- Stiffness: the one-point rule above. The terms with `U` are reduced, as the Timoshenko element's shear.
- Mass: `int N^T M N dx` by the two-point rule, `N = [N_1 Phi_1, N_2 Phi_2]`.
- Loads: the first six amplitudes take point and distributed loads. A line load `f` on the section's nodes gives
  `L m^T f`, an end load `Phi_i^T f`.
- Every node of a mesh has the same number of DOFs. `unused_amplitudes` lists the ones to hold where a node has
  fewer fields, and refuses a node whose elements carry different ones.

## Implementation

`LinearSectionFieldBeamElement3D`, `SectionSpan` (station and two sets of fields) and `SectionOperators` in
`pre_processing/element_library/linear/beam/fosdt/section_field/`. The element reads
`element_dictionary["section_span_per_element"]`. `section_state(U_e)` gives `U'` and `U` at the middle for the
provider's stresses.

## Limits

- The fields come from the caller, and the result is as good as they are. A load on part of a wall needs more
  fields, or fields made for it, than loads on the member's ends.
- The section provider has no public door to the station operators yet, and job files cannot name this element.
- No geometric stiffness, large rotation, wall loads, thermal loads, precurvature or pretwist.
- The one-point rule does not see a field that alternates from node to node. Read stresses at an element's middle,
  or at a node from `U` averaged over its neighbours.

## Verification

`tests/test_section_field_element.py`, on a solid section assembled in `tests/section_field_sections.py`:

| Case | Reference | Agreement |
|---|---|---|
| Rigid motions, section changing nonlinearly along the member | zero energy | 1e-12 of the stiffness |
| Every unknown kept, tapered, tip loads and a load on the section's mesh | the unreduced beam, assembled in the test | 1e-8 |
| Fewer fields, a different number at each node | the work of the loads grows with the fields, below the unreduced beam's | – |
| Uniform rectangle, tip force and torque | beam theory with Saint-Venant's constant | 0.5 % |
