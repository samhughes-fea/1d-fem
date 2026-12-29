# Example 29: the IEA 15 MW blade as a beam, built ply by ply

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | the blade job (`blade_beam_job` with `laminate_for` and `layers_for`), whose section provider (anisotropic-section-model) stacks each segment's laminate; the eigen solver and the 6 × 6 table sections (`section_matrix.txt`) |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.19 | the blade lofted from windIO (`blade_from_windio`), the windIO layers as layer extents (`layer_extents_from_windio`) and each cut's layers (the section jet's `layer_assignment`, through `_shared/windio_blade.layers_for`) |
| [plybook](https://github.com/samhughes-fea/plybook) | input | v0.3.0 | the ply book of the windIO materials and layers (`book_from_windio`), which binds each segment's layers to its laminate (`PlyBook.laminate`) |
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
describe a later structural design than the report's.

## Model

| | |
|---|---|
| Blade | windIO file of catalogue key `iea15`, 117 m, prebent, twisted; 48 layer extents, none skipped |
| Beam | 80 `LinearTimoshenkoBeamElement3D` on the pitch axis, root clamped; each element's pretwist rate from the twist gradient |
| Sections | thin-walled, one cut at each element's mid-span, about 360 wall segments each; no taper coupling (`taper=False`) |
| Analysis | eigen, 6 modes; no stress stations, so no modal ply stresses are written |
| Mesh study | 10, 20, 40 and 80 elements, both beams |

In three short span ranges (where the web layers start, where they end near the tip, and on
one suction-side skin bay between the webs) the kernel builds walls that no windIO layer
reaches ([implicit-geometry-kernel#281](https://github.com/samhughes-fea/implicit-geometry-kernel/issues/281)).
Such a segment keeps its wall label at the kernel's wall thickness. The example gives it a
stand-in ply at that thickness: the web's skin ply on a web and the outer skin ply on a
skin. The run lists the segments that take one (`stand_ins` in `summary.json`).

The blade is lofted with a pinched trailing edge (`trailing_edge="pinch"`, in
`_shared/windio_blade.py`). The geometry kernel's default is a medial edge, which layered
jobs do not yet bond ([EX-007](../../../docs/d/D10_bug_log.md#ex-007)).

## Results

The script writes `summary.json` and two figures beside this file, all git-ignored:

- `figures/sections.png`: the layered sections against the published tables, element by
  element and station by station;
- `figures/modes.png`: the first flap and edge modes of the layered beam and of the beam on
  the tables, and the mesh study.

Every number and figure here is computed from the blade database's files, so none is
committed ([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)).

## Checks

| Check | Reference | Tolerance |
|---|---|---|
| Root section mass, smaller principal EI and GJ | windIO elastic properties at the root cut | 1 % |
| Blade mass | the tables' mass per length on the same elements | 1.5 % |
| First flap and first edge frequency | the 1d-fem beam on the windIO elastic properties | 2 % |
| First flap frequency, 40 elements | the same blade with 80 elements | 0.5 % |
