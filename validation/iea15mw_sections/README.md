# IEA 15 MW blade-section validation

Validates 1d-fem's two section models on three stations of the IEA Wind 15 MW published blade: the root (r = 4.0 m), maximum chord (r = 28.2 m) and 70 % span (r = 84.7 m). The models are the thin-walled section (`thin_walled_from_cut`, `hoop="free"`) and the 2D layered `Q8` section (`section_mesh` with the geometry kernel's mesher, `section_solid_mesh`). Each station is checked against two independent programs on the same model:

- PreComp;
- a CalculiX `C3D20R` prism.

The comparison with a shell-fem shell segment of the same loft needs two tools, so under the shared verification standard (G-0024) it is a global study and is kept with the toolchain's cross-tool studies, not here.

```
python validation/iea15mw_sections/run.py
```

`run.py` needs implicit-geometry-kernel and takes about a minute. It computes the 1d-fem sections and reads the other models from `reference/`, then writes `summary.json`, `report.md`, `sections.png` and `stiffness_differences.png`. All of these, and `reference/`, are git-ignored: a model whose reference has not been made on this machine is left out of the comparison.

## Same geometry for every model

implicit-geometry-kernel (IGK) cuts each station with one idealised layup (`examples/_shared/iea15mw_stations.py`):

- the sandwich skin all round;
- the carbon of the spar caps inside the skin between the webs;
- the two foam-cored webs.

There is no trailing-edge reinforcement. The layups come from the PreComp inputs of the published blade, copied from shell-fem example 24.

Every model, PreComp included, uses this geometry and these layups. The comparisons therefore test the mechanics, not how each model describes the blade.

| Reference | How it is made | Written to |
|---|---|---|
| PreComp | WISDEM's PreComp on the same idealised sectors and webs (`make_precomp_reference.py`) | `reference/precomp_idealised.json` |
| CalculiX prism | the 2D mesh extruded 2 chords into `C3D20R` bricks (`C3D15` wedges for its triangles), with a rigid tip. The 6×6 is fitted from the strain energies of 21 load cases over the middle 35 % (`prism.py`, `make_prism_reference.py`, about an hour per station) | `reference/prism_*.json` |
| CalculiX prism, stresses | the 70 % span mesh of `examples/blade/11_blade_section_2d` (two rows per ply) extruded 2 chords into 12 fully integrated `C3D20` bricks and `C3D15` wedges; Gauss point stresses of a slice at mid-length under that example's section forces (`make_interlaminar_reference.py`, a few minutes). Compared in `examples/blade/11_blade_section_2d` | `reference/prism_20_interlaminar.json` |

The scripts in the second column make the references; 1d-fem depends on none of their tools. The prisms are of the 2D mesh itself, so a prism reference made before the geometry kernel's mesher was used has to be made again.

## Results

Every number and figure here is computed from the blade database's files, so none is committed ([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)). `report.md` holds the full tables after a run, with differences relative to the thin-walled section and bending about the tension centre with the shear forces free. `tests/test_iea15mw_validation.py` checks that every station runs; the comparisons are tested on public sections in [`verification/blade_section_prism`](../../verification/blade_section_prism/README.md).

### Reading the comparison

What the comparison shows for this blade stays with its numbers, on the machine that ran it. The same models are compared on public sections, with their results, in [`verification/blade_section_prism`](../../verification/blade_section_prism/README.md). Some differences come from the methods themselves:

- **2D against thin-walled.** The 2D mesh is the section's true material: its spar caps end on the inner faces of the webs. The thin-walled caps run between the web mid-lines, so the two hold different amounts of carbon. `run.py` also compares the two with the 2D cap stiffness scaled to the same carbon.
- **2D against the CalculiX prism.** The 2D section assumes free warping and is the long-prism limit; the clamped ends of a short prism restrain warping and stiffen it. Only the compliance diagonals of the four-chord fit are used: its shear coupling terms are small differences of large bending energies.
- **PreComp.** It measures wall areas along the outer mould line, which overstates EA and flap EI by about t/(2R). It stacks every lamina inward from the outer surface at full thickness, so skins that overlap at the trailing edge count twice; `make_precomp_reference.py` clips each skin to half the local section thickness. Its GJ is low on multi-cell sections, a known shortfall.
- **Thick skins at the trailing edge.** Where the skins close on each other, the mesher fills each side only up to the medial axis, and the tail behind it to the tip. A max-chord prism needs more than 15 GB of memory, so it has not been made.
