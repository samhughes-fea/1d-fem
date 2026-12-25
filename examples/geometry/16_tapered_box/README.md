# Example 16: a tapered composite box

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | static jobs with thin-walled sections per element, `section_taper.txt` (with `[Section_Taper_Laminate]`) and `layup_sensitivity.txt` |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | input | b507b3e | `ThinWalledSectionAnalysis` of each box section; `thin_walled.taper.section_taper` for each element's taper coupling; `LayupParameter` |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.12.0 | ply cards (`Ply`) |

## The example

A 4 m CFRP box cantilever, 0.4 m wide, whose depth falls linearly from 0.5 m at the root
to 0.2 m at the tip, under a 10 kN tip force along `z`. The caps are
`[45/−45/0/0/0/0/−45/45]` and the webs `[45/−45/−45/45]`, 0.5 mm plies. Each Timoshenko
element has its own thin-walled section (the box at the element's mid-length) and, in
`section_taper.txt`, the taper coupling of its walls, computed by `section_taper` from the
box at the element's two ends (`docs/u/U6_thin_walled_section_input.md`).

1. **Tip deflection.** In a tapered beam the inclined caps carry part of the shear, so the
   webs see `V_z − M_y h'/h` instead of `V_z` (Resal). At the root that leaves the webs
   40 % of the shear. Two references:
   - the unit-load integral of the tapered beam, `δ = ∫ F₁ᵀ K_t(x)⁻¹ F(x) dx`, with `K_t`
     the section stiffness at `x` plus its taper coupling;
   - Resal's formula: the same integral on the untapered section, with `V_z` replaced by
     `V_z − M_y h'/h`.

   The same meshes without `section_taper.txt` (a stepped, piecewise prismatic beam)
   converge to the integral without the coupling, which shows the size of the effect.
2. **Layup sensitivities of the tapered sections.** `layup_sensitivity.txt` asks for the
   derivatives of the tip deflection and the compliance with respect to two cap ply
   angles, a cap ply thickness, and a web ply angle and thickness. The taper coupling
   changes with the plies too; 1d-fem differentiates it through its split by laminate
   (`[Section_Taper_Laminate]`). Each derivative is compared with central differences of
   two re-solved jobs, whose taper rows are recomputed from the changed laminates.

```
python examples/geometry/16_tapered_box/run.py
```

About 50 seconds.

![Tapered box](figures/tapered_box.png)

## Results

| | tip deflection |
|---|---:|
| unit-load integral, with the taper coupling | 20.322 mm |
| Resal's formula | 20.322 mm |
| unit-load integral, without the taper coupling | 20.945 mm |
| 1d-fem, 16 tapered elements | 20.316 mm |
| 1d-fem, 32 tapered elements | 20.321 mm |
| 1d-fem, 32 stepped elements (no `section_taper.txt`) | 20.944 mm |

The Resal effect makes this box 3.0 % stiffer than its stepped model. The taper coupling
reproduces Resal's formula to 5 × 10⁻⁷, so the two references agree. With the coupling,
1d-fem converges to them as `h²` (middle panel): 0.03 % with 16 elements and 0.008 % with
32. Without it, the stepped beam converges just as well, but to a deflection 3 % too large.
A finer stepped mesh does not remove that error, because no prismatic section carries
shear in its caps.

The ten layup derivatives (five parameters, two responses) agree with central differences
within 6 × 10⁻⁸ (right panel). That includes the change of the taper coupling with the ply
thicknesses and angles.
