# Example 13: one job at every level of resolution

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | a static job on a thin-walled section; its Gauss-point section forces, nodal projections and `wall_stresses.csv` |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | input | 40cc01a | `ThinWalledSectionAnalysis` of the box (its stiffness and flexibility) |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.12.0 | ply cards (`Ply`) |

## The example

A 4 m CFRP box cantilever, 0.6 × 0.3 m, carries a 10 kN tip force along `z` on 16
Timoshenko elements with a thin-walled section. The caps are `[45/−45/0₈/−45/45]` and
the webs `[45/−45/−45/45]`, in 0.5 mm plies. One static job writes its results at five
levels. Each level is checked against a reference worked out by hand in `run.py`.

| Level | Where 1d-fem writes it | Reference |
|---|---|---|
| 1 beam | `U_global.csv`: the tip deflection | unit-load integral of the section's flexibility, `∫ F₁ᵀ C F dx` |
| 2 Gauss points | `tertiary_results/gaussian/section_forces/` | statics: `V_z = P`, `M_y = P (L − x)` at each element's middle |
| 3 nodes | `tertiary_results/nodal/nodal_section_forces.csv` | statics (shown, not checked) |
| 4 walls | `wall_stresses.csv`: `N_xx` around the section | `(A₁₁ − A₁₂²/A₂₂) ε_x`, with `ε_x = ε − z κ_y` from the beam strains and `A` of each wall by classical laminate theory |
| 5 plies | `wall_stresses.csv`: `σ₁₁` at the ply faces | classical laminate theory by hand: the bottom cap's mid-plane strain and curvature, `N_ss = M_ss = 0`, and each ply's reduced stiffness |

The plies are the beam theory's own recovery, so levels 4 and 5 check the recovery chain
rather than a different model. That chain runs from beam strains to wall strains, wall
resultants, ply strains and ply stresses.

```
python examples/beam_theory/13_resolution_levels/run.py
```

About 5 seconds.

![Resolution levels](figures/resolution_levels.png)

## Results

| Level | 1d-fem | reference | difference |
|---|---:|---:|---:|
| 1 tip deflection | 14.878 mm | 14.891 mm | −0.09 % |
| 2 `M_y`, `V_z` at the Gauss points | | | 0 (to round-off) |
| 4 `N_xx` around the section | 213 kN/m in the caps | | 8 × 10⁻⁷ |
| 5 `σ₁₁` through the bottom cap | 49.6 MPa in the 0° plies | | 2 × 10⁻⁴ |

**Level 1.** The tip deflection carries the `h²` error of 16 linear Timoshenko elements.

**Level 2.** Here the job is exact. A linear Timoshenko element has constant
curvature, so it holds one moment, which equals the true moment at the element's middle
(left panel). Both Gauss points carry that value.

**Level 3.** Projected to the nodes, the element values average to the exact moment at
every interior node. At the ends, where only one element contributes, they miss it: the
root reads 38.75 kN m instead of 40. Gauss-point and element values are the solution;
nodal values are a projection of it.

**Levels 4 and 5.** At the root element's middle, `N_xx` around the box (middle panel) and
`σ₁₁` through the bottom cap (right panel) match the hand calculation, to 8 × 10⁻⁷ and
2 × 10⁻⁴ of their largest values. The hand calculation lets every wall bend across its width on its
own (`M_ss = 0`). In the job the walls are joined at the corners, so the webs hold back a
little of the caps' cross-bending, and that is the difference left. Each 0° ply carries about 49 MPa. The ±45° plies carry 10 MPa, and the stress steps where the
plies change.
