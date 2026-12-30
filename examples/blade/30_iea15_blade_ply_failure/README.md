# Example 30: ply failure along the IEA 15 MW blade at rated wind

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | the blade job (`blade_beam_job` with `laminate_for`, `layers_for` and `line_loads`), whose section provider (anisotropic-section-model) stacks each segment's laminate; the static solver, the Gauss-point section forces and the ply check (`ply_strength.txt`, `ply_failure.csv`) |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.19 | the blade lofted from windIO, the windIO layers as layer extents and each cut's layers, as in [example 29](../29_iea15_blade_beam/README.md) |
| [plybook](https://github.com/samhughes-fea/plybook) | input | v0.3.0 | the ply book of the windIO materials and layers (`book_from_windio`) |
| blade database (private) | data | catalogue key `iea15` | the IEA Wind 15 MW windIO file (geometry, layup, material strengths) and the turbine's published rotor performance table (`reference_results/performance.csv`), looked up by `examples/_shared/private_data.py` |

## The example

The blade of [example 29](../29_iea15_blade_beam/README.md), built the same way
(`_shared/windio_blade.py`), carries the steady aerodynamic load of the rated wind speed.
With `ply_strength.txt` in the job, 1d-fem checks every ply of every wall at every Gauss
point by four criteria (maximum stress, Tsai-Wu, Hashin, Puck) and writes
`ply_failure.csv`. The example reads the section forces and the exposures along the span.

```
python examples/blade/30_iea15_blade_ply_failure/run.py
```

It needs `pip install -r requirements/geometry.txt` (the kernel and plybook) and a
checkout of the blade database (see [`_shared/`](../../_shared/README.md)); without the
database it prints `Skipped`. It takes about 10 minutes, in the slow lane of `run_all.py`.
`ply_failure.csv` is about 450 MB; the example reads it once.

## Load

The load is that of the published performance table's row with the largest blade root moment
(rated wind). Per blade:

- **Flap**, job `+Z` (towards the suction side): `q = c r^n` with `r` from the root, `n` and
  `c` fitted so that the resultant is a third of the rotor thrust and its root moment the
  published blade moment.
- **Edge**, job `−Y` (towards the leading edge, the way the blade turns): the same shape,
  scaled so that its moment about the rotor axis is a third of the torque.

The load is sampled at 401 points along the span, linear between them. Gravity, rotation
and the aerodynamic pitching moment are left out: this is the aerodynamic thrust and torque
alone, a load case for the example, not a design load.

## Strengths

The windIO materials give the strengths. The carbon spar-cap material (`CarbonUD`) has
fibre strengths only, with zero transverse and shear strengths, so those three are taken
from the glass unidirectional material (`glass_uni`, the same epoxy); the stand-in is
recorded in `summary.json` (`strength_stand_ins`). Gelcoat and foam are isotropic, with
one tensile, compressive and shear strength each.

## Model

| | |
|---|---|
| Blade | windIO file of catalogue key `iea15`, 117 m, prebent, twisted |
| Beam | 20 `LinearTimoshenkoBeamElement3D` on the prebent pitch axis, root clamped; each element's pretwist rate from the twist gradient, so each is a chain of 8 sub-elements; 16 Gauss points per element |
| Sections | thin-walled, one cut at each element's mid-span, pinched trailing edge, as in example 29 |
| Analysis | linear static; ply checks at every Gauss point; no wall-stress tables (an empty `[Stress_Station]` block) |
| Plies | the windIO layers the kernel places on each wall segment; a segment no layer reaches is an error, not a stand-in ([EX-006](../../../docs/d/D10_bug_log.md#ex-006)) |

## References

**Statics.** The section forces at a point of the beam follow from the load beyond it.
The hand calculation takes the load samples on the beam axis (the straight elements
between the prebent nodes), sums their resultant and their moment about the point, and
resolves both in the section's frame: along the element, with `y` and `z` turned about it
by the element's pretwist from its mid-span cut to the sub-element that holds the point.
The pretwist turns part of the flap moment into the section's edge moment, which is the
sawtooth in the edge forces of the figure. The prebent axis puts the edge load off the root's
axis, which gives a torsion there.

A linear Timoshenko element's shear is constant along it in fixed axes, and each
sub-element's moment is constant along it. In the section frame the shear steps from one
sub-element to the next, since the pretwist turns their frames. So the checks set the mean
shear of the two Gauss points either side of an element's centre beside the mean of the
statics at the same two points, each in its own sub-element's frame (EX-010), and the moment
of a sub-element's two Gauss points beside the statics at the sub-element's centre.

**Laminated-beam theory by hand.** At the Gauss point of the most-stressed carbon ply,
each wall of the section is a laminate on its reference line, with its `A11`, `B11` and
`D11` from its plies. Plane sections under the beam's own Gauss-point axial force and
bending moments give the strain at the ply, and its fibre stress follows from the ply's
stiffness.

There is no independent reference for the exposures: they are what the windIO layup gives
under this load, and the example reports them without a check.

## Results

The script writes `summary.json` and two figures beside this file, all git-ignored:

- `figures/forces.png`: the load and the section forces along the span, against the statics;
- `figures/exposure.png`: the largest exposure over the section at each Gauss point, per
  criterion and per material, and the ply points of the most-exposed Gauss point.

Every number and figure here is computed from the blade database's files, so none is
committed ([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)).

The exposures step at element boundaries, because each element's shear is constant along
it, and fall along each element with its moment. They are a beam model's: walls are
thin-walled laminates with no local buckling, no stress concentrations and no
through-thickness stresses, and the carbon's shear strength is the glass stand-in.

## Checks

| Check | Reference | Tolerance |
|---|---|---|
| Flap and edge shear at the root element's centre | statics of the applied load, in the section frame | 0.5 % |
| Flap and edge moment at the root sub-element's centre | the same | 0.5 % |
| Torsion at the root sub-element's centre | the same | 1 % |
| Flap moment at mid-span | the same | 0.5 % |
| Fibre stress of the most-stressed carbon ply | classical laminated-beam theory by hand | 2 % |

The element's consistent load and its fields are not exact for a load that grows as a
fractional power of `r`, which sets the statics tolerances.
