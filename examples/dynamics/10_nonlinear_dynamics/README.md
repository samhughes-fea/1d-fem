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

The energy balance error is the numerical dissipation of HHT (`alpha = -0.05`), which damps the
beam's stiff axial and shear modes; it is largest while the beam moves fastest.

The mass is the reference-configuration mass, so the gyroscopic terms of the rotary inertia
are left out; they scale as `I / (A L_e^2)` and are negligible for slender beams.

`tests/test_nonlinear_transient.py` runs smaller versions of these jobs, a follower tip load
against the nonlinear static solution, and oscillator checks of the integrator.
