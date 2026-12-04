# Where the 2D GBT torsion-distortion error comes from

On the thin aluminium box of `tests/test_gbt_2d_sections.py` (0.3 × 0.12 m, 2 mm walls,
1.5 m cantilever, 16 `LinearGBTBeamElement3D` elements), GBT on the 2D section mesh puts the
torsion-distortion mode 3.6 % above a CalculiX `C3D20R` model of the same mesh (79.7 Hz
against 76.9 Hz), while GBT on the thin-walled section is within 2 %. This example switches
the three suspected causes one at a time:

1. **Discretisation of the 2D section mesh**: plies split into 1, 2 or 4 rows through the
   2 mm wall (`rows_per_ply`), and 6, 12, 24 or 48 elements along each wall
   (`elements_along`).
2. **Poisson restraint in the 2D modes**: the distortional modes are in-plane modes of the
   section in plane strain, and the membrane hoop strain of their axial warping stays
   restrained (anisotropic-section-model, `solid/cross_section_modes.py`). With `nu = 0`
   neither restraint exists.
3. **Corners**: mitred corners (`junctions="auto"`, the default) against wall strips tied
   at their mid-line ends (`junctions="tie"`).

Every 2D variant is compared with CalculiX on that same 2D mesh, extruded into 60 `C3D20R`
bricks along the span, so the reference refines with the mesh. All runs use 8 distortional
modes (the frequencies are converged by 8 modes; see
[gbt_cross_section_modes.md](../../docs/element_library/gbt_cross_section_modes.md)).

```
python examples/gbt_2d_box_study/run.py      # needs ccx on the PATH, a few minutes
```

![Torsion-distortion frequency against CalculiX](gbt_2d_box_study.png)

Each bar is one eigen job's second frequency divided by the second frequency of the
CalculiX model of the same mesh ([summary.json](summary.json) has all eight frequencies of
every run).

| Variant | Section elements | 2D GBT (Hz) | CalculiX (Hz) | 2D GBT gap | Thin-walled GBT gap |
|---|---|---|---|---|---|
| baseline: 1 row, 12 along, mitred | 48 | 79.73 | 76.92 | +3.65 % | −1.92 % |
| 2 rows through the wall | 96 | 79.10 | 76.32 | +3.65 % | −1.15 % |
| 4 rows through the wall | 192 | 78.84 | 75.84 | +3.96 % | −0.52 % |
| 6 along each wall | 24 | 83.68 | 79.30 | +5.52 % | −4.85 % |
| 24 along each wall | 96 | 78.13 | 76.05 | +2.73 % | −0.79 % |
| 48 along each wall | 192 | 77.56 | 75.64 | +2.53 % | −0.26 % |
| 4 rows, 48 along | 768 | 77.37 | 75.59 | +2.35 % | −0.19 % |
| tied corners | 48 | 123.72 | 90.76 | +36.3 % | −16.9 % |
| `nu = 0` | 48 | 76.32 | 75.03 | +1.72 % | −1.79 % |
| `nu = 0`, 48 along | 192 | 74.29 | 73.84 | +0.61 % | −0.19 % |

## What it shows

- **Through the thickness: not the cause.** Two or four rows through the wall lower both
  the 2D GBT beam and the CalculiX model by about 1 % together, so the gap stays at 3.6 to
  4.0 %. One quadratic row is a little stiff in wall bending, but the 3D reference, built
  from the same mesh, is stiff in the same way. (It does mean the baseline reference is
  1.4 % above the converged 75.6 Hz, and the thin-walled beam is within 0.2 % of that.)
- **Along the walls: about a third of it.** The gap falls from 5.5 % (6 along) to 3.65 %
  (12), 2.7 % (24) and 2.5 % (48). The 2D modes are the section's own in-plane eigenmodes,
  and the GBT beam uses them as fixed shapes along the whole span, so a coarse mesh along
  the wall stiffens the modes themselves; the 3D model only sees a coarse mesh locally.
  Twelve elements along a wall, the meshing the 2D GBT tests use, are not enough for 1 %.
- **Poisson restraint: about half of it.** With `nu = 0` the gap halves at 12 along
  (1.72 %) and nearly closes at 48 along (0.61 %), while the converged `nu = 0.3` gap is
  2.35 %. So on a fine mesh about 1.7 percentage points come from the Poisson restraint the
  2D modes keep: the plane-strain in-plane problem and the restrained hoop strain of the
  modes' membrane warping, which `solid/cross_section_modes.py` itself notes can make a
  membrane-dominated mode's `C` up to `1 / (1 - nu^2)` (10 %) stiffer than the thin-walled
  value. The rest (0.6 %) is GBT's own truncation.
- **Corners: mitre them.** Strips tied at their mid-line ends make both models far too stiff
  (the 3D model 18 % and 2D GBT 61 % above the mitred results). The ties lock the corners of
  the in-plane modes. The default `junctions="auto"` mitres this box, so the tie case only
  shows how much the corner treatment matters; it is not part of the 3.6 %.

## What would reduce it

1. Mesh the walls finer along their length for 2D GBT (24 or more elements per wall here);
   this is a choice in the job, no code change.
2. Release the Poisson restraint of the 2D distortional modes in the section provider:
   plane stress across the wall for the in-plane problem, and a free hoop strain in the
   membrane part of the mode warping (as the thin-walled modes have, `N_ss = 0`). That is
   anisotropic-section-model's code (`solid/cross_section_modes.py`), not 1d-fem's, and
   would take most of the remaining 2.35 %.
