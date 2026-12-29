# Example 10: nonlinear transient dynamics

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | nonlinear (HHT) and linear transient jobs with corotational Timoshenko elements; the section is an isotropic `section.txt` |

## The example

`[Transient] nonlinear = true` integrates the geometrically nonlinear equations of motion,
`M a + C v + F_int(u) = F(t)`, with the elements' own internal force and tangent stiffness: the
corotational, total and updated Lagrangian and geometrically exact elements that nonlinear static
jobs use. The scheme is HHT-alpha (`scheme = hht`, `hht_alpha` in [-1/3, 0]; `alpha = 0` is the
trapezoidal rule), with Newton at every time step under the `[Newton]` tolerances
(`src/onedfem/processing/transient/nonlinear_time_integration.py`).

```
[Transient]
enabled = true
time_step = 0.005
end_time = 2.4
nonlinear = true
scheme = hht
hht_alpha = -0.05
```

```
python examples/dynamics/10_nonlinear_dynamics/run.py
```

Two jobs of 16 `CorotationalTimoshenkoBeamElement3D` elements, each run nonlinear and linear:

1. **Swinging beam.** A 1 m aluminium beam, 20 mm square, pinned at its root (free to turn
   about `y`), is released from horizontal under its own weight (nodal weights). The reference
   is the rigid compound pendulum `phi'' = (3 g / 2 L) cos phi`, solved by an ODE integrator. The
   beam's first bending mode is about 16 Hz against a swing of about 2 s, so its elastic bending
   is a small correction.
2. **Suddenly applied tip load.** A cantilever (10 x 20 mm) gets a tip force `P L^2 / EI = 1`
   at `t = 0` and keeps it, with Rayleigh mass damping (10 % of critical at the first mode). The
   reference is the static elastica (Bisshopp and Drucker 1945).

![Nonlinear transient dynamics](figures/nonlinear_dynamics.png)

The beam nodes are triangles (nodal values from the solution). Time-step values are markers, one
per step shown and never joined; the dashed lines are the references.

| Check | Result |
|---|---|
| Swing: largest tip-angle error against the rigid pendulum, 480 steps over 2.4 s | 2.2 mrad |
| Swing: largest energy balance error (kinetic + strain - work of the weight) | 3.9e-4 J of 5.3 J |
| Swing: Newton iterations per step (mean, largest) | 4.6, 6 |
| Swing, linear transient: tip drop at 2.4 s | 42 L (falls without bound) |
| Step: final tip deflection / L, nonlinear (elastica 0.30172) | 0.30139 |
| Step: final tip shortening / L, nonlinear (elastica 0.05643) | 0.05631 |
| Step: final tip deflection / L, linear (`P L^3 / 3 EI`: 0.33333) | 0.33300 (still settling at the end time) |

About its reference configuration the linear model can only move the nodes downward, so the
swinging beam falls straight down and stretches without bound, and the step-loaded cantilever
settles at `L / 3` with no shortening.

## Undamped step: the transient itself against an independent model

The step case above settles onto the elastica, so it checks where the motion ends, not the
motion. Here the same cantilever and load run undamped for 2.6 periods (0.15 s, 300 steps
of 0.5 ms) with the trapezoidal rule (`hht_alpha = 0`, no numerical damping), and the
whole tip history is checked.

The reference is a different discretisation of the same planar rod, written in `run.py`:
a discrete elastic rod of straight links with lumped masses, axial springs and bending
springs on the turning angles, integrated by velocity Verlet at half its stability limit.
It is run with 80 and 160 links and extrapolated (it converges at second order; the
extrapolation moves it by 0.06 % of the peak). It leaves out rotary inertia and shear,
which are about 10⁻⁴ here.

![Undamped step](figures/undamped_step.png)

| Check | Result |
|---|---|
| Tip deflection over 2.6 periods, largest difference / peak | 1.0 % |
| Tip shortening over 2.6 periods, largest difference / peak | 0.67 % |
| First peak tip deflection / L (rod 0.5450 at 27.5 ms) | 0.5448 at 27.5 ms |
| Linear transient, peak tip deflection / L (`2 P L^3 / 3 EI` = 0.667) | 0.664 |

The tip overshoots the elastica (0.302 L) to 0.545 L and swings back nearly to the start,
shortening by up to 0.2 L. The linear model overshoots to two thirds of L and keeps a
longer period. The difference from the rod oscillates at the higher modes' frequencies
and grows slowly with time: it is the 16 linear elements' frequency error. With 32
elements (run once, not part of the example) it falls to 0.50 %.

**The mesh warning is expected.** The step jobs log that their mesh may be too coarse (EL-013):
an element's measure reaches 1.4 on the 16 elements of the two
step-loaded cantilevers, over the 0.5 of [R9](../../../docs/r/R9_large_rotation.md#mesh-for-slender-beams).
The mesh is still fine enough: the damped beam settles within 0.2 % of the elastica, and the
undamped one stays within 1.0 % of the independent rod.

The energy balance error is the numerical dissipation of HHT (`alpha = -0.05`), which damps the
beam's stiff axial and shear modes; it is largest while the beam moves fastest.

The mass is the reference-configuration mass, so the gyroscopic terms of the rotary inertia
are left out; they scale as `I / (A L_e^2)` and are negligible for slender beams.

`tests/test_nonlinear_transient.py` runs smaller versions of these jobs, a follower tip load
against the nonlinear static solution, and oscillator checks of the integrator.
