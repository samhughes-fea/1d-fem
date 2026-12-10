# Example 15: a space truss of bars

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | a static job of `LinearBarElement3D` bars in any direction, its displacements and the bars' `N_axial` |

## The example

A four-bay boom of triangular cross-section, 4 m long with a 0.6 m triangle, built from
36 pultruded CFRP tubes (40 × 3 mm, E = 120 GPa along the fibres): three longerons, a
batten triangle and three diagonals per bay. The three root joints are held. At the tip,
a 4 kN force pushes the top joint down, and a ±1.5 kN pair on the two lower joints twists
the tip triangle.

```
python examples/beam_theory/15_space_truss/run.py
```

Each tube is one `LinearBarElement3D` pointing along its own axis. Bars take any direction
([R1](../../../docs/r/R1_bar_truss.md)). The joints carry no moment, so the three
rotations of every node are held. A pin-jointed truss needs only the axial modulus and
the area, so the tubes' laminate enters as E and A in `section.txt`.

The truss is statically determinate: 36 bars and 12 free joints give 36 equations. This
gives three references that use no stiffness matrix, all computed in `run.py`:

1. **Member forces** from equilibrium alone, by the method of joints (one 3 × 3 balance per joint).
2. **Joint displacements** from compatibility: every bar's elongation is `N L / EA`.
3. **Tip deflection** by virtual work, `Σ N n L / EA`, with `n` the bar forces of a unit load at the tip joint.

![Space truss](figures/space_truss.png)

Left: each bar is coloured by its force, which is constant along a bar. The triangles are
the joints of the deformed truss (displacements × 17). Right: every bar's 1d-fem force
(filled marker) against the method of joints (hollow diamond).

| Check | 1d-fem against the reference |
|---|---|
| Bar forces, largest difference / largest force | 7 × 10⁻¹³ |
| Joint displacements, largest difference / largest displacement | 1.4 × 10⁻¹⁰ |
| Tip joint deflection along −z, 12.59 mm by virtual work | 12.59 mm, to 10⁻¹⁰ |

The top longeron of the root bay carries the largest tension, 29.8 kN, and the lower-left
one the largest compression, 12.5 kN. For a truss of bars the finite
element solution is the exact one, so the differences are round-off.

`tests/test_bar_rotated.py` checks a tripod and a two-bay boom the same way.
