# Example 27: ply checks over load cases, their envelope and its sensitivities

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | static jobs with `ply_strength.txt`; `section_forces.txt` checks, their envelope and its layup sensitivities (`layup_sensitivity.txt`) |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | input | v0.20.0 | the thin-walled box section, `SectionStrength` and the strengths (`material_strength`) |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | ply cards (`Ply`) |

## The example

A design is checked against many load cases. Their section forces often come from another
tool, such as an aeroelastic run or a certification load set. `section_forces.txt` takes
them as six section forces per load case and station. With `ply_strength.txt`, the job
checks the plies under every row and writes the envelope over the cases
([R20](../../../docs/r/R20_ply_failure.md#under-section-forces-from-elsewhere-with-an-envelope)).
With `layup_sensitivity.txt` it adds the derivatives of the critical exposures with respect
to the ply angles and thicknesses. The beam solve plays no part in any of this.

The beam is a 6 m CFRP box, 0.6 × 0.3 m, clamped at one end and meshed with 12 Timoshenko
elements. It uses example 03's material and strengths, and it is symmetric neither top to
bottom nor front to rear:

| Wall | Layup | Thickness |
|---|---|---:|
| bottom cap | `[45/−45/0₈/−45/45]` | 6 mm |
| top cap | `[45/−45/0₆/−45/45]` | 5 mm |
| rear web | `[45/−45/−45/45]`, 0.6 mm plies | 2.4 mm |
| front web | `[45/−45/−45/45]` | 2 mm |

There are five tip load cases: flap up 25 kN, flap down 20 kN, edgewise 30 kN, torsion
25 kN m, and flap with torsion (10 kN and 10 kN m). Each is solved as an ordinary static
job. Their section forces at the first Gauss point of every element then go to a sixth job
as `section_forces.txt`, which makes 60 rows.

1. **Reproduction.** Each row's exposures against the case job's own `ply_failure.csv` at
   the same Gauss point.
2. **Envelope.** `section_force_envelope.csv` against the largest exposure over the cases,
   taken by hand from `section_force_checks.csv`, together with the case that sets it.
3. **Sensitivities.** `section_force_envelope_sensitivity.csv` against differences of the
   envelope. Each difference changes the laminate by a small step (0.01° or 0.2 µm),
   holds the section forces and runs the checks again. The parameters are a 0° ply and the
   outer +45° ply of the bottom cap, and the outer +45° ply of the rear web.

```
python examples/design/27_load_case_envelopes/run.py
```

About 2.5 minutes (22 jobs).

![Load-case envelopes](figures/load_case_envelopes.png)

## Results

| Check | difference |
|---|---:|
| 60 rows × 5 criteria against the case jobs' own `ply_failure.csv` | 8 × 10⁻¹³ |
| envelope and its governing case against the cases by hand | 0 |
| 42 derivatives where the envelope is smooth, against central differences | 2 × 10⁻⁶ |
| 6 derivatives at kinks, against the closer one-sided difference | 0.7 % |

**Reproduction.** A section-force check is the job's own ply check with the forces given.
Handing back a solved job's Gauss-point section forces reproduces its exposures to
round-off, with `M_y` negated as R20 says.

**The envelope** (left panel) is set by the edgewise case from the root to x = 4.1 m. There
it peaks at f = 0.41 (Tsai-Wu) in a 0° ply of the top cap, at the rear corner (the thinner cap). Towards the tip the bending moments fade but the torque does not. From
x = 4.6 m the torsion case governs instead, at f = 0.112 in the front web, the thinner web
(middle panel).

**Sensitivities** (right panel). Where the envelope is smooth, the derivatives match
central differences to 2 × 10⁻⁶. At the root, a micrometre more of the bottom cap's 0° ply
lowers the envelope by 4.9 × 10⁻⁵, and a degree on its outer +45° raises it by
2.5 × 10⁻⁴. Where torsion governs, the two angle derivatives sit on a kink: the
governing point is about to switch, so the forward and backward differences disagree. The job's derivative is one of the two one-sided slopes and matches
the closer difference to 0.7 %, which is the step's own first-order error on a derivative
as small as 4 × 10⁻⁷ per degree.

`near_tie` is true for all 48 envelope derivatives, not only the 6 at kinks. The 0° plies of
a cap carry identical stresses, so the bottom of one 0° ply and the top of the next tie
exactly. Such ties leave the derivative unchanged, because the tied points move together.
A sizing loop should read `near_tie` as a warning, not as a verdict.
