# V25 · The corotational beams on the 45° bend cantilever

**Kind of check:** published study. `tests/test_bend45_cantilever.py` puts the corotational beams through large
rotation out of their own plane, on a curved mesh, and compares the tip with a published solution.

## The case

A cantilever bent in plan to a 45° arc of radius 100 is clamped at one end and loaded at the other by a force
normal to its plane (Bathe and Bolourchi 1979). The force keeps its direction. The section is a unit square with
`E = 1e7`, `G = 5e6`, `I_y = I_z = 1/12` and `J = 1/6`. The arc starts at the origin along `+y`, with its centre at
`(100, 0, 0)`, so the tip starts at `(29.29, 70.71, 0)`, and the force is along `+z`. The mesh is straight elements
whose nodes lie on the arc.

## The reference

The reference is the geometrically exact (Simo–Reissner) solution by shooting of Surmont and Coache (arXiv
2412.09146, 2024), Table 8, given to 0.01. The same table lists nine finite element solutions. Between them they
spread by 0.2 to 1.0 on each coordinate, the most at 300 (Bathe and Bolourchi; Simo and Vu-Quoc 1986; Cardona and
Géradin 1988; and others).

Tip positions `(x, y, z)`:

| Force | Reference | Simo and Vu-Quoc | 1d-fem, Timoshenko, 64 el. | Timoshenko, 32 el. | Euler–Bernoulli, 32 el. |
|---:|---|---|---|---|---|
| 300 | 22.24, 58.78, 40.19 | 22.33, 58.84, 40.08 | 22.246, 58.780, 40.189 | 22.250, 58.786, 40.176 | 22.249, 58.783, 40.181 |
| 600 | 15.68, 47.15, 53.47 | 15.79, 47.23, 53.37 | 15.686, 47.152, 53.471 | 15.695, 47.166, 53.451 | 15.694, 47.161, 53.457 |

On 64 elements `CorotationalTimoshenkoBeamElement3D` gives the reference to its last digit. The torsion constant
matters: with Saint-Venant's `J = 0.1406` for the square, in place of the benchmark's `1/6`, the tip at 600 moves
to `(15.56, 46.89, 53.60)`.

The mesh needs enough elements. On 8 elements, the count used in the 1979 paper, the tip at 600 is
`(16.54, 48.82, 51.48)`, and on 16 it is `(15.78, 47.33, 53.25)`. The beam is about 270 radii of gyration long, so
the corotational elements lock on a coarse mesh ([EL-013](../d/D10_bug_log.md#el-013), R9). The answer does not
depend on the number of load steps: 6 and 20 steps give the same tip to 1e-3.

## What is tested, and the tolerance

`CorotationalTimoshenkoBeamElement3D` and `CorotationalEulerBernoulliBeamElement3D`, 32 elements, 6 load steps, at
both forces: each coordinate of the tip within 0.05 of the reference. Thirty-two elements are within 0.02 of 64, and
64 give the reference to its rounding (0.005), so 0.05 leaves room for both and is still well inside the spread of
the published finite element solutions.

## References

- K.-J. Bathe and S. Bolourchi, Large displacement analysis of three-dimensional beam structures, *International
  Journal for Numerical Methods in Engineering* 14 (1979) 961–986.
- J. C. Simo and L. Vu-Quoc, A three-dimensional finite-strain rod model. Part II: computational aspects, *Computer
  Methods in Applied Mechanics and Engineering* 58 (1986) 79–116.
- F. Surmont and D. Coache, Geometrically exact static 3D Cosserat rods problem solved using a shooting method,
  arXiv 2412.09146 (2024).
