# Example 30: ply failure along the IEA 15 MW blade at rated wind

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | the blade job (`blade_beam_job` with `laminate_for`, `layers_for` and `line_loads`), whose section provider (anisotropic-section-model) stacks each segment's laminate; the static solver, the Gauss-point section forces and the ply check (`ply_strength.txt`, `ply_failure.csv`) |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.11 | the blade lofted from windIO, the windIO layers as layer extents and each cut's layers, as in [example 29](../29_iea15_blade_beam/README.md) |
| [plybook](https://github.com/samhughes-fea/plybook) | input | v0.2.0 | the ply book of the windIO materials and layers (`book_from_windio`) |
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
`ply_failure.csv` is about 450 MB (1.6 million ply points); the example reads it once.

## Load

The published performance table's row with the largest blade root moment is at 10.66 m/s
(rated): rotor thrust 2.457 MN, aerodynamic torque 19.91 MN m, blade root moment
65.46 MN m. Per blade:

- **Flap**, job `+Z` (towards the suction side): `q = c r^n` with `r` from the root, `n` and
  `c` fitted so that the resultant is a third of the thrust (819 kN) and its root moment
  the published blade moment. This gives `n = 1.155`.
- **Edge**, job `−Y` (towards the leading edge, the way the blade turns): the same shape,
  scaled so that its moment about the rotor axis (hub radius 3.97 m) is a third of the
  torque.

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
| Sections | thin-walled, one cut at each element's mid-span, as in example 29 |
| Analysis | linear static; ply checks at every Gauss point; no wall-stress tables (an empty `[Stress_Station]` block) |
| Stand-in plies | the webs of the last cut (114.1 m), where no windIO web layer reaches ([implicit-geometry-kernel#281](https://github.com/samhughes-fea/implicit-geometry-kernel/issues/281)) |

## References

**Statics.** The section forces at a point of the beam follow from the load beyond it.
The hand calculation takes the load samples on the beam axis (the straight elements
between the prebent nodes), sums their resultant and their moment about the point, and
resolves both in the section's frame: along the element, with `y` and `z` turned about it
by the element's pretwist from its mid-span cut to the sub-element that holds the point.
The pretwist turns part of the flap moment into the section's edge moment, which is the
sawtooth in the edge forces below. The prebent axis puts the edge load off the root's axis,
which gives a torsion of −176 kN m at the root.

A linear Timoshenko element's shear is constant along it and each sub-element's moment is
constant along it. So the checks set the shear of the two Gauss points either side of an
element's centre beside the statics at the centre, and the moment of a sub-element's two
Gauss points beside the statics at the sub-element's centre.

**Laminated-beam theory by hand.** At the Gauss point of the most-stressed carbon ply,
each wall of the section is a laminate on its reference line, with its `A11`, `B11` and
`D11` from its plies. Plane sections under the beam's own Gauss-point axial force and
bending moments give the strain at the ply, and its fibre stress follows from the ply's
stiffness.

There is no independent reference for the exposures: they are what the windIO layup gives
under this load, and the example reports them without a check.

## Results

![Load and section forces](figures/forces.png)

The flap shear steps from element to element and the moments follow the statics of the
load. At the root, the beam carries 820.4 kN of flap shear, a 65.32 MN m flap moment and a
−6.49 MN m edge moment.

![Ply exposures](figures/exposure.png)

The largest exposure over the section at each Gauss point, per criterion and per material
(markers at Gauss points only), and the ply points of the Gauss point with the largest
exposure.

- **Root to 55 m.** Every exposure is below 1. The largest is the biaxial glass of the
  shear webs, from 0.65 at 12 m rising outboard.
- **Shear webs, from 58.7 m.** The webs' biaxial glass passes 1 at 58.7 m and reaches 1.85
  (Tsai-Wu) at 94 m, under 165 MPa of in-plane shear; maximum stress and Puck give 1.60.
  The windIO webs are thin there (about 1 mm of biaxial glass each side of the foam at
  65 % span) and carry the flap shear.
- **Trailing edge, 82 to 100 m.** The unidirectional glass and the gelcoat next to the trailing-edge
  closure reach 2.26 and 2.07 at 93 to 99 m, under 43 to 44 MPa of
  in-plane shear (maximum stress mode `t12`). All four criteria agree there.
- **Spar caps.** The carbon passes 1 only from 87.9 to 94 m, and only by Tsai-Wu (1.08) and
  Puck (1.03): in-plane shear of 18 MPa with −271 MPa along the fibres, on the suction
  side. The shear strength there is the glass stand-in, so this exceedance says as much
  about the stand-in as about the cap. Maximum stress and Hashin stay below 1 (0.97). The
  most-stressed carbon ply along the fibres, at 99.6 m, carries −356 MPa.

The exposures step at element boundaries, because each element's shear is constant along
it, and fall along each element with its moment. Finer elements would smooth the steps; the
largest values would not change by much, since they are set by the walls' thickness.

These are the published layup's ply stresses under this load case, and a beam model's: walls
are thin-walled laminates with no local buckling, no stress concentrations and no
through-thickness stresses. The database notes that the published IEA 15 MW blade does
not meet its design requirements as a structure (Scott et al. 2022). Exposures above 1 in
the outboard webs and at the trailing edge are in line with that, and are not a fault of the
chain.

## Checks

| Check | Reference | Tolerance |
|---|---|---|
| Flap and edge shear at the root element's centre | statics of the applied load, in the section frame | 0.5 % |
| Flap and edge moment at the root sub-element's centre | the same | 0.5 % |
| Torsion at the root sub-element's centre | the same | 1 % |
| Flap moment at mid-span | the same | 0.5 % |
| Fibre stress of the most-stressed carbon ply | classical laminated-beam theory by hand | 2 % |

The statics agree to 0.2 to 0.33 %: the element's consistent load and its fields are not
exact for a load that grows as `r^1.155`. The fibre stress is within 0.8 %. The values are
in `summary.json` and in [V19](../../../docs/v/V19_worked_examples.md).
