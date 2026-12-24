# Example 28: sizing ply thicknesses to a first-ply-failure target

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | static jobs with `ply_strength.txt` and a `strength` response in `layup_sensitivity.txt` (KS aggregate and its adjoint derivatives) |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | input | 11a45f2 | the thin-walled box section and the strengths (`material_strength`) |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.12.0 | ply cards (`Ply`) |

## The example

A `strength` response in `layup_sensitivity.txt` is a KS aggregate of the ply exposures of
a static job ([R21](../../../docs/r/R21_layup_sensitivity.md)):

```
KS = f_max + ln(Σ exp(ρ (f_i − f_max))) / ρ,
```

which is a smooth stand-in for the largest exposure and lies above it by at most `ln(n) / ρ`.
One adjoint solve gives its derivatives with respect to the ply angles and thicknesses,
which is what a sizing loop needs.

The beam is example 03's 6 m CFRP box (0.6 × 0.3 m), with caps `[45/−45/0₈/−45/45]` and
webs `[45/−45/−45/45]`, on 8 Timoshenko elements. Two tip load cases size it: a flapwise
force of 40 kN and a torque of 40 kN m.

- **Design variables.** The thickness `t_0` of every 0° cap ply and the thickness `t_w` of
  every web ply. Both start at 0.5 mm.
- **Target.** First-ply failure at twice each load, which is a KS exposure of 0.5 in each
  case, with ρ = 500.
- **Response.** The `exposure` criterion (maximum stress and Tsai-Wu) over every ply point
  of every Gauss point. Each derivative is the sum of the per-ply derivatives.

The example makes three checks:

1. **Derivatives.** The 2 × 2 matrix `∂KS_case / ∂(t_0, t_w)` at the start, against central
   differences (a step of 0.1 µm).
2. **Sizing.** Newton's method on `KS_flap = KS_torsion = 0.5`, with one flap job and one
   torsion job per iteration. An exposure falls roughly as `1 / t`, so each step is taken
   in `u = 1 / t`, where the equations are nearly linear. A step in `t` itself would make
   the webs negative in the first iteration.
3. **The sized design.** Its largest exposure in `ply_failure.csv` against the KS value:
   `0 ≤ KS − f_max ≤ ln(n) / ρ = 0.018` with `n = 10 240`.

```
python examples/design/28_strength_driven_layup/run.py
```

About 2 minutes (14 jobs).

![Strength-driven layup](figures/strength_driven_layup.png)

## Results

| Check | 1d-fem | reference | difference |
|---|---:|---:|---:|
| `∂KS/∂(t_0, t_w)` at the start | −693.4, −7.41; −0.274, −356.5 per m | central differences | 3 × 10⁻⁸ of the largest entry |
| Newton residual after 3 iterations | 5.5 × 10⁻⁹ | | |
| flap: KS − f_max | 0.0055 | between 0 and 0.018 | |
| torsion: KS − f_max | 0.0124 | between 0 and 0.018 | |

**Derivatives.** The matrix is nearly diagonal. The 0° cap plies set the flapwise exposure
and the web plies set the torsional one. Thicker caps barely help the webs in torsion, and
thicker webs help the flapwise case only a little.

**Sizing.** The residual falls as 0.31, 0.052, 1.6 × 10⁻⁴ and 5.5 × 10⁻⁹, which is
quadratic once it is close. The first step overshoots the flapwise case (0.55), because
the `1 / t` model is only approximate. The second step corrects it.

**The sized design** has 0.425 mm 0° cap plies and 0.183 mm web plies, and its mass per
length falls from 13.02 to 10.73 kg/m (−18 %). The largest exposures are 0.494 under the
flapwise force (in the front web at the root)
and 0.488 under the torque. First-ply failure therefore lies at 2.02 and 2.05 times the
loads, just beyond the target, by the KS margin. A larger ρ brings `f_max` closer to the
target, at the price of a less smooth response.
