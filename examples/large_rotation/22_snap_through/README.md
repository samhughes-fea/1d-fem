# Example 22: snap-through of a toggle frame

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | nonlinear buckling jobs with corotational Euler-Bernoulli elements, traced by arc length and by load control (`[Buckling] continuation_method`); isotropic `section.txt` |

## The example

Williams' toggle frame (1964) is two straight members, each spanning 12.943 in. They meet
at an apex 0.386 in above their clamped ends: `E = 10.3e6 psi`, `A = 0.183 in²`,
`I = 9.0e-4 in⁴`. A load `P` at the apex pushes it down. The frame stiffens at first, then
reaches a limit load. Past it, it softens as the members bend into an S and the apex passes
through the chord. It stiffens again once the apex hangs below the chord.

Load control cannot follow the falling branch, because past the limit point there is no
nearby equilibrium at a higher load. Arc length (`continuation_method = arc_length`,
[U13](../../../docs/u/U13_nonlinear_buckling.md)) steps a fixed distance along the path
instead, so the load can fall and rise again.

The reference is the extensible Kirchhoff rod with the same stiffnesses, solved by
shooting in `run.py`. By symmetry each member carries half the load, and the apex keeps
its slope and stays on the axis. For a given apex deflection, the shooting finds the root
moment, the horizontal thrust and the load that put the rod's end there. Corotational
Euler-Bernoulli elements share the rod's kinematics: no shear, and axial strain from the
section force.

The job puts 100 lb at λ = 1. Arc length runs with `arc_length_radius = 0.05` in until λ
passes 1. Load control runs 25 equal increments to the same load. A mesh study repeats the
arc-length job with 2, 4, 8 and 16 elements per member.

```
python examples/large_rotation/22_snap_through/run.py
```

About 80 seconds.

![Snap-through](figures/snap_through.png)

## Results

| Check | 1d-fem | reference | difference |
|---|---:|---:|---:|
| load along the whole path, 32 elements, worst `|P − P_rod| / P_limit` | | | 0.20 % |
| largest load among the arc-length steps | 33.858 lb | limit load 33.861 lb | −0.008 % |
| load-control states on the falling branch | 0 | | |

**The path.** Arc length takes 51 steps with no step cut. It passes the limit load at
`w = 0.23 in` and follows the falling branch down to 31.3 lb at `w = 0.40 in`. The load
rises again as the members straighten below the chord. Each step lies on the rod's path
(left panel). The step just before the load falls is 0.008 % below the rod's limit load;
the limit lies between two steps.

**Load control** gives the same states up to 32 lb. The next increment asks for 36 lb,
which has no equilibrium near `w = 0.16 in`, so Newton converges on the far side, at
`w = 0.50 in`. That is a jump of a third of an inch that skips the whole falling branch
(`w` from 0.23 to 0.475 in). It reports every increment as converged and never shows the
limit point. A load-controlled job can only tell you that a snap happened between two
increments. Arc length shows where and how.

**The shapes** (middle panel) are the job's nodes at five steps, with the rod's shape at
the same deflection. Near the limit load each member bends into a shallow S. On the rising branch it hangs as an inverted arch.

**Mesh.** The worst error along the path falls from 141 % of the limit load with 2
elements per member to 30 %, 2.9 % and 0.20 % with 4, 8 and 16 (right panel). That is
about the fourth order of the elements' cubic bending field. Two elements per member
cannot form the S, so the coarse frames snap at the wrong load.
