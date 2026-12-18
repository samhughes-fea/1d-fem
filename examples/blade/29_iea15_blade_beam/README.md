# Example 29: the IEA 15 MW blade as a beam, built ply by ply

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | the blade job (`blade_beam_job` with `laminate_for` and `layers_for`), whose section provider (anisotropic-section-model) stacks each segment's laminate; the eigen solver and the 6 × 6 table sections (`section_matrix.txt`) |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.15 | the blade lofted from windIO (`blade_from_windio`), the windIO layers as layer extents (`layer_extents_from_windio`) and each cut's layers (the section jet's `layer_assignment`, through `_shared/windio_blade.layers_for`) |
| [plybook](https://github.com/samhughes-fea/plybook) | input | v0.2.0 | the ply book of the windIO materials and layers (`book_from_windio`), which binds each segment's layers to its laminate (`PlyBook.laminate`) |
| blade database (private) | data | catalogue key `iea15` | the IEA Wind 15 MW windIO file and its published beam properties (`structure.elastic_properties`), looked up by `examples/_shared/private_data.py`; the definition report's Table 2-1 (`reference_results/reference_results.yaml`) |

## The example

The IEA Wind 15 MW blade (117 m) goes from its windIO file to a beam through the suite.
implicit-geometry-kernel lofts the blade and places each of the 18 windIO layers on it as
layer extents, plybook makes the ply book of the windIO materials and layers, and
`blade_beam_job` cuts one thin-walled section per element. Each wall segment of a cut takes
the stack of the layers that reach it, innermost first, with the skins' outer face on the
outer mould line.

```
python examples/blade/29_iea15_blade_beam/run.py
```

It needs `pip install -r requirements/geometry.txt` (the kernel and plybook) and a
checkout of the blade database (see [`_shared/`](../../_shared/README.md)); without the
database it prints `Skipped`. It takes about 4 minutes, in the slow lane of `run_all.py`.

## Reference

The windIO file publishes the blade's own beam properties at 26 stations: the 6 × 6
stiffness and the inertia table, in the chord frame about the pitch axis. They are the
reference twice:

- **Sections.** Each element's section against the tables at its cut: mass per length, the
  smaller and larger principal bending stiffness, and the torsional stiffness. The three
  stiffnesses are taken from the compliance under pure moments, so they do not depend on
  the reference point or on the frame.
- **Beam.** A second 1d-fem job on the same nodes whose sections are the tables
  themselves (`section_matrix.txt`, each turned by its cut's twist into the blade frame).
  Its frequencies differ from the layered beam's only through the sections.

The definition report (Gaertner et al. 2020, Table 2-1) gives 65,250 kg, 0.555 Hz flap and
0.642 Hz edge. Those are shown for context and not checked: the tables of this windIO file
add up to 66,912 kg, so they describe a later structural design than the report's, and a
beam on them gives 0.507 Hz flap and 0.693 Hz edge.

## Model

| | |
|---|---|
| Blade | windIO file of catalogue key `iea15`, 117 m, prebent, twisted; 48 layer extents, none skipped |
| Beam | 80 `LinearTimoshenkoBeamElement3D` on the pitch axis, root clamped; each element's pretwist rate from the twist gradient |
| Sections | thin-walled, one cut at each element's mid-span, about 360 wall segments each; no taper coupling (`taper=False`) |
| Analysis | eigen, 6 modes; no stress stations, so no modal ply stresses are written |
| Mesh study | 10, 20, 40 and 80 elements, both beams |

In three short span ranges the kernel builds walls that no windIO layer reaches
([implicit-geometry-kernel#281](https://github.com/samhughes-fea/implicit-geometry-kernel/issues/281)):

- the webs and the skin bays between them from 11.65 m to 11.94 m, where the web layers start;
- the suction-side skin bay between the webs from 23.88 m to about 24.7 m;
- the webs from 109.84 m, where the web layers end, to 114.2 m.

Such a segment keeps its wall label at the kernel's wall thickness. The example gives it a
stand-in ply at that thickness: the web's skin ply on a web and the outer skin ply on a
skin. With 80 elements, the stand-ins are the webs of the six cuts from 110.4 m to 114.1 m
and one suction skin segment at 24.1 m (`stand_ins` in `summary.json`).

## Results

![Section properties](figures/sections.png)

The layered sections against the published tables, element by element (filled squares at
each cut) and station by station (hollow diamonds).

- **Root to 2.2 m.** The section is a circle of one laminate, and it matches the tables
  to 0.2 % in mass, bending and torsion. This tests the chain's geometry, units and frames.
- **Mass.** The blade comes to 67.40 t, against 66.92 t from the tables on the same
  elements, 0.7 % more. Locally the difference runs from −12 % to +9 % up to 112 m.
- **3.7 to 9.5 m, the root transition before the webs.** The layered sections are 4 to
  14 % stiffer.
- **11 to 17 m, where the webs begin.** Flap bending is 11 to 18 % lower and torsion 11 to
  23 % lower. The kernel's webs start at 11.65 m, and the tables interpolate linearly
  between stations at 11.7 m and 17.55 m.
- **30 to 90 m.** Flap bending is 4 to 11 % above the tables. Edge bending peaks at +17 %
  near 65 m, where the mass is also 9 % above them. Torsion is between −13 % and +1 %.
- **91 to 112 m.** Edge bending is 11 to 42 % below the tables and torsion 16 to 29 %
  below.
- **The last 4 m.** Sections and tables shrink by orders of magnitude here, and the
  tables' last station is the tip itself, so the relative differences there say little.

The differences are within what two section models of one layup give when they read it
differently: here thin walls on the mould line against the tables' own section tool.

![Modes and mesh study](figures/modes.png)

| | Layered sections | Published tables | Difference | Report (earlier design) |
|---|---|---|---|---|
| First flap mode | 0.5115 Hz | 0.5065 Hz | +1.0 % | 0.555 Hz |
| First edge mode | 0.6893 Hz | 0.6931 Hz | −0.5 % | 0.642 Hz |
| Blade mass | 67.40 t | 66.92 t | +0.7 % | 65.25 t |

The two beams' first flap and edge modes have the same shape (each element's field drawn
through its shape functions, nodal values as triangles). The mesh study shows the layered
beam's flap frequency rising 1.1 %, 0.6 % and 0.3 % with each doubling of the elements.
Each doubling also halves the spacing of its section cuts. The table beam converges faster
because its sections interpolate 26 stations.

## Checks

| Check | Reference | Tolerance |
|---|---|---|
| Root section mass, smaller principal EI and GJ | windIO elastic properties at the root cut | 1 % |
| Blade mass | the tables' mass per length on the same elements | 1.5 % |
| First flap and first edge frequency | the 1d-fem beam on the windIO elastic properties | 2 % |
| First flap frequency, 40 elements | the same blade with 80 elements | 0.5 % |
