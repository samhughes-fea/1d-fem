# Example 11: 2D section stresses of an IEA 15 MW blade section

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | the section mesher and thin-walled cut (`interfaces.blade`) and the Gauss-point drawing |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | input | v0.25.0 | the 2D layered section (`SolidSectionAnalysis`, interface stresses) and the thin-walled ply stresses it is compared with |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.14.0 | ply cards (`Ply`) for the station's laminates |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.19 | the station's section geometry (`Airfoil`, `Station`, `BladeGeometry`) and its cut |
| blade database (private) | data | catalogue key `iea15` | the IEA Wind 15 MW station profiles, layups and materials (`precomp_sections`), looked up by `examples/_shared/private_data.py` |

This example solves one section under given forces, which is anisotropic-section-model's scope, and reads the blade's derived PreComp file rather than building it from windIO through the kernel and plybook. It stays here until 1d-fem's section mesher moves down and plybook can build the blade ([#169](https://github.com/samhughes-fea/1d-fem/issues/169)).

## The example

The 70 % span section of the IEA Wind 15 MW blade (r = 84.7 m, chord 3.27 m) is cut by
implicit-geometry-kernel and meshed by it with layered `Q8` elements, two rows per ply. It
carries the section forces 20 m inboard of a 200 kN flapwise tip force, together with a
100 kN·m torque. The example compares the 2D stresses with the thin-walled model's ply
stresses, and shows two things only the 2D section can give: interlaminar stresses where
a web meets a spar cap, and the through-thickness state of a sandwich panel.

```
python examples/blade/11_blade_section_2d/run.py
```

It needs implicit-geometry-kernel (`pip install -r requirements/geometry.txt`, Python 3.11 or later) and takes about a minute.
The figures and `summary.json` are written here, git-ignored. The comparison with the 3D solid
needs the prism reference, which
`validation/iea15mw_sections/make_interlaminar_reference.py` makes with CalculiX in a few
minutes; without it that part is left out.

## Model

| | |
|---|---|
| Section | `examples/_shared/iea15mw_stations.py`, station 20: layout 2D-F, two webs |
| Skin | gelcoat, glass triax, foam core, glass triax (the station's sandwich panel layup) |
| Spar caps | carbon UD, inside the skin between the webs |
| Webs | glass biax, foam core, glass biax |
| Mesh | `section_mesh(cut, laminates, section_solid_mesh, rows_per_ply=2)`: the geometry kernel's mesher, `Q8` elements with `T6` at the trailing-edge tip |
| Section forces | `[N, M_y, M_z, V_y, V_z, T] = [0, -4 MN·m, 0, 0, 200 kN, 100 kN·m]` |

## Results

Every number and figure here is computed from the blade database's files, so none is
committed ([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)).

`figures/section_mesh.png` shows the mesh coloured by material, with close-ups of the rear web
at the pressure-side cap and of the sharp trailing edge.

**Axial stress** (`figures/axial_stress.png`). The carbon caps carry the bending. The mean
cap stress of the 2D section is compared with the thin-walled model's. They differ mostly
because of the geometry: the 2D mesh is the section's true material, whose caps end on the inner
faces of the webs and curve below the skin, so they hold less carbon than the thin-walled
caps, which run between the web mid-lines along the skin's.

**Interlaminar shear on the ply interfaces** (`figures/interface_shear.png`).
`SolidSectionAnalysis.interface_stresses` recovers σnn, τsn and τxn on all ply interfaces
from the two element rows of each ply next to the interface. The largest interlaminar shear is
at the foot of the rear web, where the web, the skin and the end of the suction-side cap
meet. It is a corner between three materials, so its peak depends on the element size:
σnn and τsn there do not converge as the mesh is refined, and τxn rises again with more
rows per ply. The peak is therefore not a strength result. It checks the stress recovery
against the solid below on the same mesh, and that is all it is used for. A thin-walled
section cannot resolve it: its walls meet at a point on their mid-lines.

### Against a 3D solid

The same mesh extruded into a CalculiX prism of fully integrated `C3D20` bricks, two chords
long and loaded so that a slice at mid-length carries the same section forces
(`validation/iea15mw_sections/make_interlaminar_reference.py`), gives the interface stresses
at the same Gauss points. Both are taken to the interfaces by the same fit (`prism_check.py`),
at the three Gauss stations along each interface, on the points away from the trailing edge
(`figures/prism_interlaminar.png`). The example checks the largest interlaminar shear
against the prism's to ± 12 %. The few triangles at the trailing-edge tip become wedges
(`C3D15`) in the prism and are left out of the comparison.

- A prism one chord long is too short: its ends reach the mid-length slice.
- Reduced-integration `C3D20R` bricks (used for the stiffness prisms) do not give these
  stresses: the interlaminar shear alternates in sign from one thin ply element to the
  next, since the bricks are up to 500 times longer than a ply row is thick.

The sharp trailing edge is drawn apart (open red rings). There the skin plies close on
each other at a zero-radius corner, so the interface stresses of the last elements grow
with refinement. They are a property of the idealised geometry, not a result; the largest
value is taken more than 2 % of the chord from the tip.

**Sandwich panel** (`figures/sandwich_panel.png`). Through the suction-side panel at 65 %
chord, the faces carry the axial stress and the in-plane shear of the torque, and the foam
core carries almost none. Transverse shear in this aft panel is negligible because the
flapwise shear goes through the webs.
