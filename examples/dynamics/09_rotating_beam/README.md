# Example 09: rotating beams

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | eigen jobs in the rotating frame (`[Rotation]`) and the Campbell table; the section is an isotropic `section.txt` |

## The example

1d-fem analyses a structure spinning at a constant rate in the rotating frame. A
`[Rotation]` block in `simulation_settings.txt` turns it on (see
`docs/u/U4_analysis_settings.md`):

```
[Rotation]
rpm = 7.55
axis = 0, 1, 0
origin = -3.0, 0, 0
omega_sweep = 0, 0.4, 0.8      # optional: a Campbell table, rad/s
```

Every element forms its rotating-frame terms in its own Gauss loop
(`src/onedfem/pre_processing/element_library/rotating_frame.py`). Four point masses per Gauss station
carry the section's mass, mass centre and second moments, and move with the element's own
field interpolation. The terms are:

- the centrifugal load;
- spin softening;
- the rotation-load stiffness of a section turning out of the plane of rotation (the propeller moment);
- the Coriolis (gyroscopic) matrix.

Eigen jobs add the stiffening of the centrifugal state, `K_sigma`. The Gauss data are
written to `rotating_frame_gauss.csv`.

```
python examples/dynamics/09_rotating_beam/run.py
```

![Campbell](figures/campbell.png)

| Check | 1d-fem against the exact value |
|---|---|
| Flap frequency of a uniform cantilever rotating about its root, Ω̄ = 0 to 12 (Hodges & Rutkowski 1981) | within 0.005 % |
| Lag frequency, ω_lag² = ω_flap² − Ω² | within 0.026 % |
| Whirl of a shaft spinning about its own axis, ω₁ ∓ Ω | within 0.006 % of ω₁ |

Both cases use 40 Euler-Bernoulli elements. The values are those after the consistent-mass fix
([EL-001](../../../docs/d/D10_bug_log.md#el-001)); before it they were 0.014 %, 0.02 % and 0.03 %. Hodges' beam is inextensible. Here the
centrifugal stretch adds Ω̄² I / (A L²) to the tension, so the section is slender enough to
make that negligible. A stubby section stiffens a little more, which is real.

The computed frequencies are markers at the speeds solved, and so are the reference
values. Only the exact whirl relation is drawn as lines. The right panel gives the
difference from the reference at every speed.

`tests/test_rotating_frame.py` covers the same checks, and also:

- the propeller moment: ω² = ω₀² + Ω² (I_z − I_y)/(I_y + I_z), exact;
- the centrifugal stretch of a bar in a static job, against the closed-form solution with spin softening;
- the point masses, which reproduce the section mass properties;
- warping and GBT extras: spin softening of ``I_ω`` on ``ψ``, and of the section mass of
  ``a_k``, with Reddy slopes left inert.
