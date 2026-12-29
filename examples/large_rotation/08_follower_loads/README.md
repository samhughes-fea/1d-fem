# Example 08: follower loads

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | nonlinear static jobs with corotational Timoshenko elements and `follower_load.txt`; the section is an isotropic `section.txt` |

## The example

A follower load is a nodal force or moment that turns with the node it acts on. It goes in
`follower_load.txt` (see `docs/u/U7_follower_load_input.md`):

```
[Follower load]
# x  y  z   F_x F_y F_z   M_x M_y M_z
1.0  0  0   0   250 0     0   0   0
```

Nonlinear static jobs turn the load with the node's rotation, `R F_0` and `J^T R M_0`, and
add its unsymmetric load stiffness to the Newton tangent at every iteration
(`src/onedfem/processing/static/follower_loads.py`).

```
python examples/large_rotation/08_follower_loads/run.py
```

A cantilever (40 `CorotationalTimoshenkoBeamElement3D` elements, slender section) carries a
tip force up to P L²/EI = 6. In one set of jobs the force stays normal to the tip. In the
other it stays vertical. The references are the planar elastica with each kind of force,
solved by shooting from the tip with continuation in the load.

![Follower and dead tip loads](figures/follower_cantilever.png)

The markers are the nodes of the deformed beam. The lines are the elastica. The right
panel gives the tip error at each load step.

| P L²/EI | Follower: tip error / L | Follower: tip rotation error (rad) | Dead: tip error / L | Dead: tip rotation error (rad) |
|---|---|---|---|---|
| 1 | 5e-6 | 3e-5 | 4e-6 | 3e-5 |
| 2 | 1.3e-4 | 2.1e-4 | 6e-5 | 1.0e-4 |
| 3 | 3.8e-4 | 5.9e-4 | 1.2e-4 | 1.7e-4 |
| 4.5 | 8.0e-4 | 1.3e-3 | 1.9e-4 | 2.2e-4 |
| 6 | 1.0e-3 | 1.9e-3 | 2.4e-4 | 2.4e-4 |

The error is discretisation: it falls about 16 times (h⁴) from 20 to 40 elements. The follower beam bends further for the same
load, curling back past the vertical, so it needs more elements for the same accuracy.

`tests/test_follower_loads.py` checks the tangent operator, the load stiffness against
finite differences, the parser, both cantilevers against the elastica, and that a linear
job refuses `follower_load.txt`.

Nodal moments in `point_load.txt` are still added to the rotation-vector DOFs as given,
without the `J^T` factor, so at large rotations they are not exactly fixed spatial moments.
This work does not change them.

**The mesh warning is expected.** The job logs that its mesh may be too coarse (EL-013):
an element's measure reaches 0.7 on the 40 elements, over the 0.5 of [R9](../../../docs/r/R9_large_rotation.md#mesh-for-slender-beams).
The mesh is still fine enough: the tip is within 0.1 % of `L` of the elastica, solved independently.
