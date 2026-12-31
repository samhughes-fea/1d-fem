# V24 · The large-deflection beams against the elastica

**Kind of check:** equations. `tests/test_elastica_cantilever.py` compares each large-deflection beam with the
elastica of a cantilever under a dead tip force. The check found bug [EL-015](../d/D10_bug_log.md#el-015).

## The reference

A clamped beam that neither shears nor stretches, with a tip force `P` that keeps its direction, bends as

    theta'' = -alpha cos(theta),   theta(0) = 0,   theta'(L) = 0,   alpha = P L^2 / EI

(Bisshopp and Drucker 1945). The test solves it by shooting (scipy, tolerance 1e-12) and checks the result against
Mattiasson's table (1981) to 1e-5. Some values:

| `P L^2/EI` | tip rotation (rad) | `u/L` | `v/L` |
|---:|---:|---:|---:|
| 1 | 0.46135 | 0.05643 | 0.30172 |
| 2 | 0.78175 | 0.16064 | 0.49346 |
| 3 | 0.98602 | 0.25442 | 0.60325 |
| 5 | 1.21537 | 0.38763 | 0.71379 |
| 10 | 1.43029 | 0.55500 | 0.81061 |

## The beam

A 1 m cantilever of solid square section, side 0.01 m (`E = 1e7`, `nu = 0.3`), with the force across it in one
plane. At this slenderness shear and stretch move the tip by less than 1e-4 of it, so the elastica is the answer.
Newton stops at a residual of 1e-9.

## Results

Each value is the computed tip value over the elastica's, minus one.

| Element | Mesh, steps | `P L^2/EI` | `u` | `v` | rotation |
|---|---|---:|---:|---:|---:|
| `CorotationalTimoshenkoBeamElement3D` | 32, 20 | 1 / 3 / 10 | -0.06 / -0.10 / -0.14 % | -0.03 / -0.05 / -0.06 % | -0.01 / -0.03 / -0.02 % |
| `CorotationalEulerBernoulliBeamElement3D` | 32, 20 | 1 / 3 / 10 | -0.03 / -0.09 / -0.13 % | -0.01 / -0.04 / -0.05 % | -0.01 / -0.03 / -0.03 % |
| `GEBTUnshearableBeamElement3D` | 16, 20 | 1 / 3 / 10 | -0.07 / -0.03 / -0.00 % | +0.01 / +0.04 / +0.06 % | +0.01 / +0.03 / +0.04 % |
| `UpdatedLagrangianTimoshenkoBeamElement3D` | 16, 40 | 1 | -2.3 % | +0.21 % | +0.15 % |
| `UpdatedLagrangianEulerBernoulliBeamElement3D` | 16, 40 | 1 | -2.2 % | +0.29 % | +0.14 % |
| `NonlinearTimoshenkoBeamElement3D` | 16, 4 to 10 | 0.1 / 0.25 / 0.5 | -0.70 / -3.0 / -9.6 % | -0.32 / -1.4 / -4.7 % | -0.18 / -1.1 / -3.7 % |
| `NonlinearEulerBernoulliBeamElement3D` | 16, 4 to 10 | 0.1 / 0.25 / 0.5 | +0.40 / +3.0 / +13 % | +0.23 / +1.4 / +6.1 % | +0.23 / +1.4 / +6.1 % |

- **Corotational.** On 32 elements they are within 0.14 %, and at `P L^2/EI = 5` 64 elements bring them within 0.01 %. On 16 elements they are 0.8 %
  stiff at `P L^2/EI = 5`: this beam is 350 radii of gyration long, and they lock on a coarse mesh of a slender beam
  ([EL-013](../d/D10_bug_log.md#el-013), R9).
- **Unshearable GEBT** is within 0.07 % on 16 elements to `P L^2/EI = 10`.
- **Updated Lagrangian.** The error is of the step's rotation squared (R9). At `P L^2/EI = 1` the deflection is
  0.50, 0.21 and 0.07 % off in 20, 40 and 80 steps. The tip's pull-in `u` is off more, 4.5, 2.3 and 1.3 %.
- **Total Lagrangian Timoshenko** is a moderate-rotation element and too stiff above 0.05 rad, as R9 says.
  `GeometricallyExactShearDeformableBeam3D` gives the same numbers: its default kernel is the same weak form (R9).
  Its `native` kernel is within 0.1 % at 0.05 rad since the fix of [EL-007](../d/D10_bug_log.md#el-007), when it was
  locked (93 % short on this beam), and 10 % too stiff at `P L^2/EI = 1`.
- **Total Lagrangian Euler–Bernoulli** is a moderate-rotation element too, and too soft: its deflection is the linear
  beam's, 0.1, 0.7, 2.8 and 10.5 % too large at `P L^2/EI` = 0.1, 0.25, 0.5 and 1. EL-015 and EL-016 are fixed.

## What is tested, and the tolerances

- Corotational, 32 elements, 20 steps, `P L^2/EI` = 1, 3 and 10: `v` and rotation within 0.25 %, `u` within
  0.5 %. That is about twice the 32-element error. At `P L^2/EI = 5`, 64 elements bring it below 0.01 %, so what is left is the mesh.
- Unshearable GEBT, 16 elements, the same loads: all three within 0.1 %, which is 1.5 times the largest error.
- Updated Lagrangian, `P L^2/EI = 1` in 40 steps: `v` and rotation within 0.5 %. `u` is not checked, because its
  2 % is the steps' error, which R9 states.
- Total Lagrangian Timoshenko, its GESDB registration (both kernels) and total Lagrangian Euler–Bernoulli at
  `P L^2/EI = 0.1` (0.05 rad), in the range they are built for: `v` and rotation within 0.5 %.
- Total Lagrangian Euler–Bernoulli against its own theory, von Kármán's, with 2, 3 and 4 integration points, its tangent
  against central differences of its force, and its buckling load: `tests/test_total_lagrangian_euler_bernoulli.py`.

The ranges of the moderate-rotation elements are not widened to make them pass. Above them, the corotational
elements are the ones to use.

## References

- K. E. Bisshopp and D. C. Drucker, Large deflection of cantilever beams, *Quarterly of Applied Mathematics* 3
  (1945) 272–275.
- K. Mattiasson, Numerical results from large deflection beam and frame problems analysed by means of elliptic
  integrals, *International Journal for Numerical Methods in Engineering* 17 (1981) 145–153.
