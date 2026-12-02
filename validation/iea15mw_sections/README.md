# IEA 15 MW blade-section validation

Validates 1d-fem's two section models on three stations of the IEA Wind 15 MW reference blade: the root (r = 4.0 m), maximum chord (r = 28.2 m) and 70 % span (r = 84.7 m). The models are the thin-walled section (`thin_walled_from_cut`, `hoop="free"`) and the 2D layered `Q8` section (`section_mesh_from_cut`). Each station is checked against three independent models:

- a shell-fem shell segment;
- PreComp;
- a CalculiX `C3D20R` prism.

```
python validation/iea15mw_sections/run.py
```

`run.py` needs implicit-geometry-kernel and takes about a minute. It computes the 1d-fem sections and reads the other models from `reference/`, then writes `summary.json`, `report.md`, `sections.png` and `stiffness_differences.png`.

## Same geometry for every model

implicit-geometry-kernel (IGK) cuts each station with one idealised layup (`examples/iea15mw/stations.py`):

- the sandwich skin all round;
- the carbon of the spar caps inside the skin between the webs;
- the two foam-cored webs.

There is no trailing-edge reinforcement. The layups come from the PreComp inputs of the published blade, copied from shell-fem example 24.

Every model, PreComp included, uses this geometry and these layups. The comparisons therefore test the mechanics, not how each model describes the blade.

| Reference | How it is made | Saved in |
|---|---|---|
| CLM shell | IGK loft 8 chords long, meshed by the kernel (`quadratic_shell_mesh`: curved 8-node quads on the wall mid-surfaces, spar caps stacked on the skin) and read by shell-fem as FSDT shells, `beam_section_properties` over the middle fifth (`make_shell_reference.py`) | `reference/shell_*.json` |
| PreComp | WISDEM's PreComp on the same idealised sectors and webs (`make_precomp_reference.py`) | `reference/precomp_idealised.json` |
| CalculiX prism | the 2D mesh extruded 2 chords into `C3D20R` bricks, with a rigid tip. The 6×6 is fitted from the strain energies of 21 load cases over the middle 35 % (`prism.py`, `make_prism_reference.py`, about an hour per station) | `reference/prism_*.json` |
| CalculiX prism, stresses | the 70 % span mesh of `examples/blade_section_2d` (two rows per ply) extruded 2 chords into 12 fully integrated `C3D20` bricks; Gauss point stresses of a slice at mid-length under that example's section forces (`make_interlaminar_reference.py`, about a minute). Compared in `examples/blade_section_2d` | `reference/prism_20_interlaminar.json` |

The references are committed because 1d-fem depends on none of their tools.

## Results

![Sections](sections.png)

![Differences from the thin-walled section](stiffness_differences.png)

Differences are relative to the thin-walled section. Bending is about the tension centre, with the shear forces free.

| Station | Model | EA | EI flap | EI edge | GJ | Centres |
|---|---|---|---|---|---|---|
| root | 2D | −0.02 % | +0.01 % | +0.01 % | +0.01 % | < 0.01 % chord |
| root | shell | +0.01 % | +0.02 % | +0.02 % | +0.02 % | < 0.01 % chord |
| root | prism (vs 2D) | 0.00 % | 0.00 % | 0.00 % | 0.00 % | all 6×6 terms within 0.01 % |
| root | PreComp | +1.97 % | +1.96 % | +1.96 % | +1.98 % | TC < 0.01 % chord |
| max chord | 2D | +5.51 % | +6.12 % | −0.61 % | −0.90 % | 0.15 % chord |
| max chord | shell | 0.00 % | +0.01 % | +0.01 % | −0.63 % | SC 0.03 % chord |
| max chord | PreComp | +0.55 % | +0.13 % | +6.50 % | −4.64 % | TC 0.16 % chord |
| 70 % span | 2D | +4.35 % | +3.82 % | +2.75 % | +4.99 % | 0.23 % chord |
| 70 % span | shell | 0.00 % | 0.00 % | +0.01 % | −0.43 % | SC 0.29 % chord |
| 70 % span | PreComp | +0.13 % | 0.00 % | +5.15 % | −25.2 % | TC 0.09 % chord |

`report.md` has the full tables. They were regenerated with the curved kernel shell mesh and the kernel's current geometry (December 2026): the 2D and PreComp rows moved with the kernel's cuts, not with the shell.

The 70 % span prism against the 2D section, as effective stiffnesses (one over each compliance diagonal):

| Prism | EA | EI flap | EI edge | GA edge | GA flap | GJ |
|---|---|---|---|---|---|---|
| 2 chords (`prism_20.json`) | 0.00 % | +0.02 % | −0.28 % | +22.7 % | +0.28 % | +19.5 % |
| 4 chords (`prism_20_4chords.json`) | 0.00 % | 0.00 % | −0.02 % | +3.1 % | −0.27 % | +2.3 % |

### Findings

- **Thin-walled against shell: passes everywhere.** EA and EI agree within 0.02 %, GJ within 0.63 %, and the shear and tension centres within 0.29 % of the chord. Both models put the walls on the same mid-lines, with the spar caps stacked on the skin.
- **2D against thin-walled: passes at the root, fails at max chord and 70 % span, for a geometric reason.** The 2D mesh follows the true outlines, so its spar caps run out to the outer faces of the webs. That gives them more carbon than the thin-walled caps, which end at the web mid-lines: 7.6 % at max chord and 4.8 % at 70 % span.
  - With the 2D cap stiffness scaled to the same carbon, max chord agrees within 1.1 % in EA, EI and GJ. At 70 % span EA is −0.2 %, flap EI −0.8 % and edge EI +0.8 %.
  - At 70 % span GJ is still 4.6 % high. That is the corner and thickness effect of 70 mm caps on 0.7 m wide cells (t/b ≈ 0.1). The plan expected effects of this order where walls are not thin.
- **2D against the CalculiX prism: equal at the root.** All 6×6 terms agree within 0.01 % of their diagonal scale, so the 2D Saint-Venant solution is the 3D solution of the prism.
- **2D against the CalculiX prism at 70 % span: equal in EA and EI; shear and torsion converge to it as the prism gets longer.** The two-chord prism is 23 % stiffer in edgewise shear and 19 % in torsion. Doubling its length cuts that to 3.2 % and 2.4 %, so the excess is the restraint of warping at the prism's ends, which in the three-cell section decays over about 0.8 m (a Benscoter beam of the prism gives half of it). The 2D section assumes free warping and is the long-prism limit. Only the compliance diagonals of the four-chord fit are used: its shear coupling terms are small differences of large bending energies and are not resolved.
- **PreComp:** EA and flap EI are up to 2 % high (at the root). PreComp measures wall areas along the outer mould line, which overstates them by about t/(2R): 2 % for the root tube. Edge EI is 5–7 % high outboard because PreComp counts the trailing-edge skins twice where they overlap: it stacks every lamina inward from the outer surface at full thickness, and over the last 10 to 20 % of chord the two 19 to 62 mm skins are thicker than the gap between the surfaces. With each skin clipped to half the local section thickness (`make_precomp_reference.py`, `reference/precomp_idealised_te_clipped.json`), PreComp's edge EI is +0.46 % at max chord and −0.36 % at 70 % span, and EA and flap EI barely move. GJ is 25 % low at 70 % span, the known PreComp shortfall for multi-cell sections.
- **Thick skins at the trailing edge.** At max chord the 62 mm skins close on each other over the last few per cent of chord. The mesher fills each side only up to the medial axis there. It used to invert an element at max chord and to overlap the two skins near the tip at 70 % span, which added 0.6 % to the 70 % span 2D edge EI and GJ. Both prisms were rerun on the corrected 70 % span mesh. A max-chord prism needs more than the 15 GB of memory available here, so it is not included.
