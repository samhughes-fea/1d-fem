# Example 14: a coupled section given as its 6 × 6 stiffness

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | static jobs on a `section_matrix.txt` table (`engine` and `beamdyn` frames) and on the thin-walled section the table came from |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | input | 42fa28a | `ThinWalledSectionAnalysis` of the box: the 6 × 6 stiffness written into the table, and its flexibility for the reference |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.12.0 | ply cards (`Ply`) |

## The example

Section properties often arrive as a table: a BeamDyn blade file, windIO elastic
properties, or the output of a cross-section code. `section_matrix.txt` takes a 6 × 6
stiffness in 1d-fem's beam axes (`engine`) or in BeamDyn's blade frame (`beamdyn`), see
[U6](../../../docs/u/U6_thin_walled_section_input.md).

The table here is the stiffness of a 6 m CFRP box, 0.6 × 0.3 m, whose caps are
`[45/−45/20₄/−45/45]` on the bottom and `[45/−45/−20₄/−45/45]` on the top, in wall axes.
In space both caps put their fibres the same way round the box, so the box twists when it
bends: a circumferentially asymmetric stiffness, as in a bend-twist coupled blade. The
webs are `[45/−45/−45/45]`, in 0.5 mm plies. Where the table comes from is the section
provider's business; this example takes it as given.

1. **Frames.** The same table written in the `engine` frame and in the `beamdyn` frame
   (`K_B = B K Bᵀ`), and the thin-walled section it came from, run as three jobs each.
2. **Response.** A 10 kN tip flap force and a 5 kN m tip torque on 32 Timoshenko
   elements, against the unit-load integral of the table's inverse, `∫ F₁ᵀ C F dx`, which
   is exact for a coupled Timoshenko beam.
3. **Reciprocity.** The tip twist under a unit flap force against the tip flap deflection
   under a unit torque (Maxwell–Betti).

```
python examples/beam_theory/14_coupled_stiffness_input/run.py
```

About 15 seconds.

![Coupled stiffness input](figures/coupled_stiffness_input.png)

## Results

| Check | 1d-fem | reference | difference |
|---|---:|---:|---:|
| `engine` and `beamdyn` tables against the thin-walled section | | | 0 (both load cases) |
| tip flap deflection under the flap force | 142.63 mm | 142.66 mm | −0.024 % |
| tip twist under the flap force | −10.244 mrad | −10.244 mrad | 2 × 10⁻¹³ |
| tip twist under the torque | 5.1616 mrad | 5.1616 mrad | 6 × 10⁻¹⁴ |
| twist per flap force against deflection per torque | −1.02442 × 10⁻⁶ rad/N | −1.02442 × 10⁻⁶ rad/N | 0 |

**The table** (left panel, normalised as `K_ij / √(K_ii K_jj)`) has two couplings. The
cap angles couple flap bending to twist (`κ_y`–`φ′`, −0.31) and extension to the shear
along `y` (`ε`–`γ_xy`, 0.36). The rest is zero to round-off.

**Frames.** The three jobs agree to the last digit: a table section is the thin-walled
section's own stiffness, and the frame map is exact.

**Response.** The flap deflection carries the `h²` error of 32 linear Timoshenko
elements; the tip twist matches to round-off in both cases. Under the flap force the
tip twists by −10 mrad, and under the torque it deflects 5.1 mm downwards.

**Reciprocity.** Both cross terms are −1.024 × 10⁻⁶ per unit load: the coupling is
symmetric, as a stiffness table must be.

Tables are 6 × 6 only. The Benscoter, third-order and GBT elements need the section's
warping or higher-order terms and refuse a table, so there is no 7 × 7 input; use the
thin-walled section for those (examples 01, 06 and 12).
