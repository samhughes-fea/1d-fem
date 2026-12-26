# Example 09: rotating beams

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | eigen jobs in the rotating frame (`[Rotation]`) and the Campbell table; isotropic `section.txt` sections for cases 1 and 2, a thin-walled composite section for case 3 |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | input | 42fa28a | `ThinWalledSectionAnalysis` of the composite box (case 3): its 6 × 6 stiffness, mass and Wagner term for the Ritz reference |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.12.0 | ply cards (`Ply`) of the composite box |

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

## Case 3: a composite box with bend-twist coupling

The section of [example 14](../../beam_theory/14_coupled_stiffness_input/README.md), a
0.6 × 0.3 m CFRP box whose caps are `[45/−45/±20₄/−45/45]`, here on a 30 m cantilever
rotating about its root (rotor axis z, flap is w). Its flap bending and twist are coupled,
K₂₆ / √(K₂₂ K₆₆) = −0.31. The job is one eigen job with an `omega_sweep` of 13 speeds, up to
three times the first flap frequency at rest, on 64 Timoshenko elements, without Coriolis
terms (`gyroscopic = false`).

The reference is a Ritz solution of the same rotating beam, written in `run.py`: Legendre
series on all six fields with the section's 6 × 6 stiffness, its mass and second moments,
and its Wagner coefficient. It takes the centrifugal tension of the stretched bar,
N = EA (cos kx / cos kL − 1) with k² = mΩ²/EA, spin softening, and the propeller moment
Ω² (μ_yy − μ_zz) φ². Removing the coupling term from the stiffness in the same Ritz shows
what the coupling does.

![Campbell table of the coupled box](figures/campbell_composite.png)

| Check | 1d-fem against the Ritz reference |
|---|---|
| Modes 1 to 4 (flap and lag), Ω / ω_ref = 0 to 3 | within 0.06 % |
| All ten modes, up to the first twist mode at 28 Hz | within 0.56 % |

The differences grow with mode number, not with speed. The two-node Timoshenko elements
converge as h²: the error of mode 9 is 2.3 % with 32 elements and 0.56 % with 64. The Ritz series has
converged: going from 16 to 20 terms per field changes no frequency by more than 10⁻⁸.

What the coupling does: at rest it lowers every flap frequency by about 5 %. The
centrifugal stiffening has nothing to do with the coupling and adds to the bending
stiffness alone, so the share of the coupling falls with speed. At three times the first
flap frequency it costs the first flap mode 0.6 % and the third 3.2 %. The lag modes do
not change, and neither does the twist mode, which gains only the propeller moment
(27.95 Hz at rest, 28.16 Hz at the top speed).

A rotor's first flap mode crosses the 1P line in this sweep, which a real blade avoids.
The speeds go that high to show the trend, not as a design.

`tests/test_rotating_frame.py` covers the same checks, and also:

- the propeller moment: ω² = ω₀² + Ω² (I_z − I_y)/(I_y + I_z), exact;
- the centrifugal stretch of a bar in a static job, against the closed-form solution with spin softening;
- the point masses, which reproduce the section mass properties;
- warping and GBT extras: spin softening of ``I_ω`` on ``ψ``, and of the section mass of
  ``a_k``, with Reddy slopes left inert.
