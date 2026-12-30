# V23 · Tension and centrifugal load on pretwisted thick sections

**Kind of check:** equations. `tests/test_pretwisted_axial_load.py` compares the untwist of pretwisted beams whose
sections are not thin with a closed form. No example or other test put axial or centrifugal load on such a beam,
which is how bug [SC-007](../d/D10_bug_log.md#sc-007) stayed hidden.

## The closed form

A straight isotropic beam with a pretwist rate `k` couples extension and twist. Where the section's warping is free,
the coupling is, to first order in `k`,

    c = k E (I_p - J_t)

(Saint-Venant torsion of a pretwisted bar; the section model's SA-005, its issue 628). It is `k E I_p` only for a
thin strip, where `J_t` vanishes. With no torque the beam turns by `theta_x' = -c N / (EA GJ - c^2)`, so its tip
turns by

- `-c N L / (EA GJ - c^2)` under a tip tension `N`;
- `-c w L^3 / (3 (EA GJ - c^2))` under the centrifugal tension of a beam spun about its root at `Omega`,
  `N(x) = w (L^2 - x^2) / 2` with `w = rho A Omega^2`.

`I_p`, `J_t`, `EA` and `GJ` come from the straight section on the same 2D mesh, so the mesh's own error drops out.

## The cases

Aluminium (70 GPa, 0.3, 2700 kg/m³), meshed in 2D from walls (`[Section_Mesh_2D]`, 12 elements along each wall, 6
through it):

- a solid 2:1 rectangle, 0.1 x 0.05 m (one wall 0.05 m thick);
- a closed 2:1 box, 0.2 x 0.1 m on its wall lines, 10 mm walls.

A 2 m cantilever of four Timoshenko elements, `k = 0.05` rad/m, either pulled at its tip by 100 kN, or loaded by its
centrifugal tension at 100 rad/s. The centrifugal tension is applied as its load, `w x` along the beam, because a
`[Rotation]` job refuses an element with a pretwist rate (issue
[#392](https://github.com/samhughes-fea/1d-fem/issues/392)).

## Results

Each value is the computed coupling or tip twist over the closed form's.

| Check | Rectangle | Box |
|---|---:|---:|
| Section solved with its twist (`element_solved_section`), coupling at 0.01 rad/m | 1.000000 | 1.00005 |
| `with_pretwist` (`[winkler] 1`), coupling at 0.01 rad/m | 2.217 | 2.575 |
| Tip twist under tension, `[winkler] 2` | 0.99999 | 1.0024 |
| Tip twist under centrifugal tension, `[winkler] 2` | 0.99999 | 1.0024 |
| Tip twist under either load, `[winkler] 1` (the default) | 2.217 | 2.575 |

`[winkler] 2` solves the 2D section with its twist and agrees. `[winkler] 1` adds the coupling as the section
model's `with_pretwist`, `k E I_p`, and untwists 2.2 and 2.6 times too much: bug SC-007. Those checks are strict
expected failures, so the test run fails, and tells us, when a fixed section model is pinned.

## Tolerances

- Section: 0.05 % at 0.01 rad/m, where the solved section's second-order terms are 5e-5 of the coupling on the box.
  They reach 2 % at 0.2 rad/m, which is why the rate is small.
- Beam: 0.5 %. At 0.05 rad/m the second-order terms (a larger coupling, a smaller GJ) move the box's twist by
  0.24 % and the rectangle's by 1e-5. Four elements reproduce the bar's stretch to 1e-9, so the discretisation adds
  nothing measurable. The tip stretch is checked too, to 0.1 %.

A wrong coupling is off by a factor of 2 or more, so these tolerances leave it no room.

## What it does not cover

Anisotropic sections, where the closed form does not hold; the rotating frame itself (spin softening, the propeller
moment), which refuses pretwisted elements (#392); thin-walled sections, which SC-007 also affects; and large
rates, where the second-order terms matter.
