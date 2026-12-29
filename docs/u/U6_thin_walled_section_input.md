# U6 · Job input: thin-walled anisotropic sections

Three optional job files describe anisotropic thin-walled sections from their walls and plies and assign them to elements. They must be given together. Sections meshed in 2D come from `section_mesh_2d.txt` instead and are assigned in the same `element_section.txt`; `laminate.txt` is then optional and only supplies ply materials (see [../r/R18_solid_sections.md](../r/R18_solid_sections.md)). A job with none of them runs exactly as before. `section.txt` is still required for every element and still supplies the properties of elements that are not assigned a thin-walled section.

## `laminate.txt`

```text
[Ply_Material]
[material_id] [E1] [E2] [G12] [nu12] [G13] [G23] [rho]
1  140e9 10e9 5e9 0.3 5e9 3.5e9 1600

[Laminate]
[laminate_id] [ply] [material_id] [angle_deg] [thickness]
1  1  1   0.0  0.125e-3
1  2  1  45.0  0.125e-3

[Laminate_Offset]
[laminate_id] [offset]
1  -0.004

[Laminate_Fixed_Surface]
[laminate_id] [fixed_surface]
1  top
```

- `[Laminate_Offset]` is optional. `offset` is the height of the laminate's mid-plane above its wall's reference line, along the wall normal; its stiffness is then taken about that line. `blade_beam_job` writes it for a spar cap stacked on a skin, whose wall stays on the skin mid-surface. Laminates not listed have no offset.
- `[Laminate_Fixed_Surface]` is optional and changes no analysis. It names the surface a laminate keeps in place when a ply thickens, for ply-thickness sensitivities ([R21](../r/R21_layup_sensitivity.md), "What a thickness holds"): `mid-plane` (the default: the offset is held), `top` (the face its last ply ends on) or `bottom`. `blade_beam_job` writes `top` for the skins and caps of thin-walled sections, whose outer face stays on the outer mould line. When you change a ply thickness `t` by hand in such a job, move the laminate's offset by `-dt/2` (`top`) or `+dt/2` (`bottom`).
- `[rho]` is optional (omit the column on every row, or give it on every row).
- `E1`, `E2`, `G12`, `G13`, `G23` must be positive and `nu12**2 * E2 / E1 < 1`.
- Plies are numbered `1..n` within each laminate. Ply 1 is the bottom ply (at \(n=-h/2\)); rows may come in any order.
- `angle_deg` is measured from the beam axis \(x\) toward the wall direction \(s\).
- Each laminate gets transverse shear factor 5/6.

Parser: `onedfem.pre_processing.parsing.laminate_parser.parse_laminate_file` returns `{laminate_id: WallLaminate}`. Each material becomes a laminate-constitutive-model `MaterialCard` (the section provider's `card_from_constants`: `E3 = E2`, `nu13 = nu12`, `nu23 = E2 / (2 G23) - 1`, which the thin-walled wall law does not use) and each ply an LCM `Ply(material, thickness, angle)`. Plies with the same constants and density share a material id when `format_laminate_file` writes the file back.

## `section_geometry.txt`

```text
[Section_Point]
[section_id] [point_id] [y] [z]
1  1  0.0  0.0
1  2  0.4  0.0
1  3  0.4  0.2
1  4  0.0  0.2

[Section_Wall]
[section_id] [wall_id] [point_start] [point_end] [laminate_id]
1  1  1  2  1
1  2  2  3  1
1  3  3  4  1
1  4  4  1  1
```

- Points are mid-line points in the section plane \((y, z)\). Walls are straight segments between them.
- A wall runs from `point_start` to `point_end`; that sets its \(s\) direction and so the side its plies stack toward (\(\mathbf{e}_n = \mathbf{e}_x\times\mathbf{e}_s\)). On a counter-clockwise cell the bottom ply is on the outside.
- Rejected: unknown point or laminate ids, zero-length walls, two walls on the same pair of points, points on no wall, duplicate ids.
- Closed cells are counted from the wall graph (`walls - points + components`).

Parser: `onedfem.pre_processing.parsing.section_geometry_parser.parse_section_geometry_file` returns `{section_id: MidlineGeometry}` (ASM's `thin_walled.MidlineGeometry`).

## `element_section.txt`

```text
[Element_Section]
[element_id] [section_id]
0  1
1  1
```

- Each listed element uses the thin-walled section `section_id`. Each section is analysed once, however many elements use it.
- Section coordinates \((y, z)\) are measured from the beam reference line through the element nodes, in the global \(y\) and \(z\) directions. The linear elements have no element frames yet, so the beam axis is global \(x\).
- Unknown element or section ids are errors.
- Element types that do not yet build their stiffness from a `SectionAnalysis` raise `NotImplementedError` when assigned a section, rather than silently using `section.txt`.
- `LinearGBTBeamElement3D` rows carry the section's warping modes. Optional columns set how many distortional modes (`[modes]`) and extra shear-lag warping modes (`[shear_modes]`) they carry. Each node then has `n_sv + shear_modes + 2 × modes` extra DOFs `Q1 … Qn`. Here `n_sv` is the number of Saint-Venant warping modes of the section (3 for a rectangular box). The warping amplitudes come first (`Q1 … Q(n_sv + shear_modes)`), then each mode's amplitude and slope. Warping restraint is all warping amplitudes zero. A diaphragm (rib) is the mode amplitudes zero; also fixing the slopes stops the mode warping. A 2D section (`section_mesh_2d.txt`) takes `[modes]` too: its modes are the in-plane eigenmodes of the meshed walls, `n_sv` is the number of its axial warping fields, and `[shear_modes]` is refused. See [../r/R4_gbt_modes.md](../r/R4_gbt_modes.md).

```text
[Element_Section]
[element_id] [section_id] [modes] [shear_modes]
0  1  2  1
1  1  2  1
```

- A fifth column `[cell_modes]` (0 or 1) is for thin-walled sections with more than one cell. The distortional modes keep the walls free of membrane shear, so they miss the motion in which the cells rack against each other with a shear flow round each cell: the slowest end effect of such a section, driven by a load on a web or on one cell. With `1` the section's cell shear-flow modes, one fewer than its cells, are the first of the element's `[modes]`, so `[modes]` stays the number carried and the DOF layout does not change (`6 0 1` on a two-cell section is one cell mode and five shear-free ones). Every element on a section asks for them, or none does. A section with one cell or none is unchanged. It needs a section provider with contract 3.26; 2D sections refuse it, and layup sensitivities are not derived with it. Without the column nothing changes.

```text
[Element_Section]
[element_id] [section_id] [modes] [shear_modes] [cell_modes]
0  1  6  0  1
```

- `LinearGeneralisedModeBeamElement3D` rows carry a basis of section fields from the section provider ([../r/R23_generalised_mode_beam.md](../r/R23_generalised_mode_beam.md)). The columns `[basis] [modes]` name it: `beam` (Saint-Venant warping only, `modes` 0), `solid_gbt` (`modes` distortional modes with their warping and Poisson companions) or `spectral` (`modes` decaying modes of the section's exact spectrum). A row without the columns takes `beam`. The section must be 2D (`section_mesh_2d.txt` or `[Section_Mesh_2D]`) and carries one basis. A job's mode-basis rows may use several sections, for example one per element along a tapered member, each the section of the element's own station; they then name one basis and one number of modes, and the job turns each section's basis to continue its neighbour's (the provider's `align_mode_basis`), warning where two neighbouring bases do not continue each other. Each node has the basis' `n - 6` extra DOFs `Q1 … Q(n-6)` after the six plane-section motions. Holding `UX … RZ` leaves the warping free; adding `Q*` clamps every field. In linear buckling and P-delta jobs (`[Type] buckling`, `[static] second_order = p_delta`) the rows take their geometric stiffness from the provider's geometric tensor of the basis, which the job builds for those two job types only (`2n` extra section solves); the prebuckling stresses are those of the whole basis state, so a support that holds the section's in-plane motion while the load is applied lowers a local buckling load. `CorotationalGeneralisedModeBeamElement3D` rows take the same columns and run in nonlinear static jobs: large rotations of the section with every field linear in the element's frame, and Brazier flattening of the fields that move the section in its plane. Local and distortional buckling are not on its load path; use a buckling job of the linear element for them. Both write `section_stresses.csv`, `interface_stresses.csv` and, with `ply_strength.txt`, `ply_failure.csv` from every field of the basis, the state at the element's centre.

```text
[Element_Section]
[element_id] [section_id] [basis] [modes]
0  1  spectral  8
1  1  spectral  8
```

## `mode_basis_support.txt` (optional)

Supports of a mode-basis beam that hold combinations of its fields, by the provider's support rows `R q = 0`:

```text
[Mode_Basis_Support]
[node_id] [kind]
0  diaphragm
8  diaphragm
```

`clamp` holds every field and `warping_free` the six plane-section motions (the same as `Q*` and `UX … RZ` in `prescribed_displacement.txt`). `diaphragm` holds the section's in-plane shape, as a rib does, and leaves its rigid motion and the warping free; `fork` holds all in-plane motion and leaves the axial motion free. A row adds its held DOFs to the prescribed displacements at zero, so a `diaphragm` at a root still needs `UX … RZ` held there. At a `diaphragm` or `fork` node the extra DOFs are turned to a support frame `z` (`q_extra = Q z`, the held combinations last), and that node's results give `z`. The job warns when an element at a support is longer than a quarter of the shortest decay length its basis keeps (spectral bases).

## `section_matrix.txt` (optional)

Sections given only as their 6 x 6 stiffness and 6 x 6 mass per length: a BeamDyn blade
file, windIO 2.0 elastic properties, VABS or BECAS output. Six rows of each matrix per
section; `element_section.txt` assigns them like the other sections (their ids must differ
from the thin-walled and 2D ones). A job of table sections alone needs neither
`laminate.txt` nor `section_geometry.txt`.

```text
[Section_Matrix]
[section_id] [frame] [matrix] [row] [c1] [c2] [c3] [c4] [c5] [c6]
1 beamdyn stiffness 1  1.2e10 0 0 0 0 3.1e8
...
1 beamdyn stiffness 6  ...
1 beamdyn mass 1  678.9 0 0 0 0 -12.3
...
1 beamdyn mass 6  ...
```

- `frame`: `engine` (1d-fem's beam axes, right-handed strains
  `[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]`), `swapped` (the swapped order,
  beam axis z, x to the trailing edge, y to the suction side: anisotropic-section-model's public
  frame before 0.11) or `beamdyn` (BeamDyn's blade frame, as a BeamDyn blade file has it, which
  is anisotropic-section-model's frame B from 0.11); see [SECTION_STIFFNESS_ORDER.md](U10_section_stiffness_order.md).
  One frame per section. `public`, the old name of `swapped`, is refused from 1d-fem 0.8.0
  (it warned in 0.7.0), with an error that names `swapped`, because
  anisotropic-section-model's public frame is B from 0.11. The same holds in `section_forces.txt`.
- Both matrices are about the beam axis through the element nodes. The mass must be a
  rigid-section mass (mass, its centre, the second moments); its rows may be left out for
  static analyses.
- The shear and tension centres are the ones the stiffness implies.
- The section provider builds each section (`SectionAnalysis.from_matrices`). A table
  section has no second-order, warping, third-order or GBT data, so buckling, Benscoter,
  third-order and GBT elements refuse it, as do `section_taper.txt`, `wall_load.txt` and
  stress recovery. Pretwisted and curved elements take the tables as they are (no
  helical-fibre or Winkler correction, which need the section's geometry).

## `[Section_Mesh]` (optional, in `section_geometry.txt`)

```text
[Section_Mesh]
[section_id] [n_sub]
1  4
```

Sets how many cubic elements each wall of a section is split into (default 1). More elements give more warping and distortional modes.

## `[Section_Junctions]` (optional, in `section_geometry.txt`)

```text
[Section_Junctions]
[section_id] [junctions]
1  faces
```

Says where the walls of a thin-walled section end. `points`, the default, runs every wall to its section points, so the material where two walls overlap counts twice. `faces` ends each wall at the face of the wall it meets, with the wall's buried end linked to the joint (anisotropic-section-model's `junctions="faces"`, its reference R2, section 3.11). The mid-lines in `[Section_Point]` stay as they are. GBT rows need a section provider that takes `faces` with a wall hoop that is `restrained`; one that does not refuses the job. `blade_beam_job(junctions="faces")` writes the block for every section.

## `[Section_Mesh_2D]` (optional, in `section_geometry.txt`)

```text
[Section_Mesh_2D]
[section_id] [elements_along] [rows_per_ply]
1  8  1
```

Meshes the listed sections in 2D from their walls and `laminate.txt` (`SectionMesh.from_thin_walled`: each ply `rows_per_ply` elements thick and each wall `elements_along` long, junctions mitred where they can be and tied elsewhere) and analyses them in 2D (`SolidSectionAnalysis`) instead of as thin walls. They are then used like `section_mesh_2d.txt` sections, and their meshes also carry how the nodes move with each ply's thickness, so they take ply-thickness sensitivities (`layup_sensitivity.txt`, [../r/R21_layup_sensitivity.md](../r/R21_layup_sensitivity.md)). A section may not be in both this block and `section_mesh_2d.txt`.

## `wall_load.txt` (optional)

```text
[Wall_Load]
[element_id] [wall_id] [p_x] [p_s] [p_n]
4  3  0.0  0.0  -2000.0
```

A uniform surface load (force per area) on a wall over an element: `p_x` along the beam axis, `p_s` along the wall direction and `p_n` along the wall normal. Rows for the same element and wall add up. GBT elements get the load on all their DOFs, so an eccentric load also drives distortion. Other elements get the resultant forces and moments (and the Benscoter warping load).

The parsed result reaches every element as `element.section_analysis` (a `SectionAnalysis`, see [../r/R14_section_analysis.md](../r/R14_section_analysis.md)).

Theory: [../r/R16_thin_walled_walls.md](../r/R16_thin_walled_walls.md).

## `thermal_load.txt` (optional)

Temperature and moisture changes from the stress-free state, on elements with a section meshed
in 2D ([../r/R24_thermal_moisture_loads.md](../r/R24_thermal_moisture_loads.md)).

```
[Material_Expansion]
[material_id] [alpha_1] [alpha_2] [alpha_3] [beta_1] [beta_2] [beta_3]
1  -0.5e-6  27e-6  27e-6  0.0  0.6  0.6

[Thermal_Load]
[element_id] [dT] [dT_dy] [dT_dz] [dC] [dC_dy] [dC_dz]
0  -100.0  0.0  0.0  0.0  0.0  0.0
```

- `[Material_Expansion]`: thermal (1/K) and moisture (per unit mass fraction) expansion
  coefficients along the material axes, for the material ids of `[Ply_Material]` or `[Solid_Material]`.
  The three `beta` columns may be left out. A material without a row does not expand.
- `[Thermal_Load]`: the change `dT + dT_dy y + dT_dz z` about the section origin, constant along the
  element, and the same for the moisture content. Columns may be left out from the right; rows of
  one element add up. A cure residual is `dT = T_service - T_stress_free`.

The load works in static and linear buckling jobs with Euler-Bernoulli, Timoshenko, Benscoter and
mode-basis elements, and in nonlinear static jobs with their corotational versions. The residual
stresses are in `section_stresses.csv`, `interface_stresses.csv` and `ply_failure.csv`. In a buckling job
the load factor scales the temperature with the other loads.

## `section_load.txt` (optional)

Loads where they act on a section meshed in 2D, for `LinearGeneralisedModeBeamElement3D`
([../r/R25_section_loads.md](../r/R25_section_loads.md)). Any of the four blocks may be left out.

```
[Section_Force]
[element_id] [y_min] [y_max] [z_min] [z_max] [F_x] [F_y] [F_z]
0  0.148 inf  -0.059 0.059  0.0 0.0 -1200.0

[Section_Pressure]
[element_id] [y_min] [y_max] [z_min] [z_max] [p]
0  -inf inf  0.0605 inf  500.0

[Section_Gravity]
[element_id] [g_x] [g_y] [g_z]
0  0.0 0.0 -9.81

[Section_End_Load]
[node_id] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]
16  0.0 0.0 500.0 200.0 0.0 0.0
```

- `[Section_Force]`: force per metre of beam, spread evenly over the area of the section elements whose
  centre is in the box.
- `[Section_Pressure]`: pressure into the material on the outline edges whose middle is in the box.
- `[Section_Gravity]`: an acceleration on every material's density.
- `[Section_End_Load]`: a force and a moment about the section origin at a node, spread as the stresses the
  section carries them with, so the beam has no end effect there. For a load through a rigid
  fitting, use `point_load.txt` and a diaphragm in `mode_basis_support.txt`.

Boxes and components are in the section's axes; `inf` and `-inf` leave a side open. Rows add up. The loads add to
those of `point_load.txt` and `distributed_load.txt`, which act on the six plane-section motions only.

## `section_taper.txt` (optional)

The taper coupling of each element's section (`SectionTaper`), in right-handed section
axes. A wall that changes position along the beam (`r' = dr/dx`) carries part of the
transverse shear in its axial stress. With the fibre strain
`eps_f = eps + z kappa_y - y kappa_z + y' gamma_xy + z' gamma_xz` the section stiffness
gains the coupling `C = int A f r'^T ds` (rows `eps`, `kappa_y`, `kappa_z`; columns
`gamma_xy`, `gamma_xz`; `f = (1, z, -y)`) and the shear term `Q = int A r' r'^T ds`
(`A` the wall's axial membrane stiffness). `section_taper` computes both from two cuts a
short step apart.

```
[Section_Taper]
[element_id] [C_eps_y] [C_eps_z] [C_ky_y] [C_ky_z] [C_kz_y] [C_kz_z] [Q_yy] [Q_yz] [Q_zz]
0 1.2e7 -3.4e8 ...
[Section_Taper_Laminate]
[element_id] [laminate_id] [C_eps_y] [C_eps_z] [C_ky_y] [C_ky_z] [C_kz_y] [C_kz_z] [Q_yy] [Q_yz] [Q_zz]
0 1 -0.0395 0.00087 ...
```

Every listed element must have a section. The optional `[Section_Taper_Laminate]` block
splits each row by laminate per unit axial wall stiffness (`C = sum_l A_l C_l`, the same for
`Q`); layup sensitivities of tapered elements on thin-walled sections need it, and so do
2D sections meshed from walls with the same laminates (`[Section_Mesh_2D]`, with
`laminate.txt`). `blade_beam_job(..., taper=True)` (the default) writes both blocks from the loft.
A layered blade job (`laminate_for`, `layers_for`: one laminate per wall segment) writes them
too: each element's rows are the section model's `section_taper` of the layered cuts either
side of its middle, with the axial stiffness of the element's own stacks, so the split names
the laminates of `laminate.txt` (until 0.8.0 such a job had to pass `taper=False`). A job by
wall label still splits its rows by the cut's wall stacks, which `laminate.txt` numbers
otherwise, so the layup sensitivities of its tapered elements are wrong (bug JI-005, #371).
The coupling is first order in the walls' slope, and the slope does not say how large its error
is: run the job with and without it and use a shell model where the deflections differ by more
than a tenth ([R15](../r/R15_thin_walled_sections.md#taper-coupling)). A job whose elements change
chord by more than 0.75 m per metre of span warns, as a trigger only.

A blade cut's taper is split by wall stack (a cap on a skin is one stack), while its 2D mesh
tags plies by layer, so for a 2D blade section the rows also carry the coupling's rate per
ply of the mesh (section contract 3.2), which `blade_beam_job(kind="2d")` writes:

```
[Section_Taper_Ply_Rate]
[element_id] [laminate_id] [ply] [kind] [C_eps_y] [C_eps_z] [C_ky_y] [C_ky_z] [C_kz_y] [C_kz_z] [Q_yy] [Q_yz] [Q_zz]
0 1 0 angle 2.1e3 ...
0 1 0 thickness -4.5e9 ...
```

`ply` counts from 0, `kind` is `angle` (per degree) or `thickness` (per metre), and a ply
not listed has a zero rate.

An element on a section meshed in 2D can take its coupling from two 2D meshes instead:

```
[Section_Taper_2D]
[element_id] [section_start] [section_end] [distance]
0 2 3 0.02
```

`section_start` and `section_end` are 2D sections of the job (`[Section_Mesh_2D]` in
`section_geometry.txt`, or `section_mesh_2d.txt`) with the same mesh topology (each node the
same material point), `distance` apart along the beam, `section_end` further along `x`:
typically cuts close either side of the element's own section. The coupling is the
provider's `solid_section_taper` of the section midway between them (the same `C` and `Q`
with the 2D axial modulus `E_x` in place of `A`). It is differentiated through the two
meshes (`solid_section_derivative(taper=)`), so layup sensitivities of a tapered 2D section
need this block, and ply thicknesses need meshes with node velocities (which also say
what a thickness change keeps fixed: the wall mid-lines, and the
surface `[Laminate_Fixed_Surface]` names, on these meshes, the outer mould
line on a section the geometry kernel meshed, [R21](../r/R21_layup_sensitivity.md)). An element takes a
row in `[Section_Taper]` or `[Section_Taper_2D]`, not both, and the file may hold the 2D
block alone.

An element with cross-section modes (`LinearGBTBeamElement3D` with `[modes]`) on a thin-walled
section can take a section that changes shape along it, so that bending, shear and torsion
load its distortional modes ([R4](../r/R4_gbt_modes.md)):

```
[Section_Taper_GBT]
[element_id] [section_m2] [section_m1] [section_p1] [section_p2] [step]
1 3 9 10 7 0.25
```

The four sections of `section_geometry.txt` lie two, one, one and two `step` before and after
the element's own along `x`. `step` is half the element's length, so they are the middle of
the element before, this element's two ends and the middle of the element after. They need the
same points and walls as the element's own section, in the same axes. At a beam's end, repeat
the end section. The row replaces the element's `[Section_Taper]` row, whose coupling it
already holds. `blade_beam_job(..., taper="shape", gbt_modes=, walls_around=)` writes the block
for a blade, with every element's cuts read on the same walls. Wall stresses and ply failure skip these elements, and layup sensitivities
refuse them.

## Sections from implicit-geometry-kernel, and `region_laminate.txt`

`onedfem.interfaces.blade.thin_walled_sections.thin_walled_from_cut` (the section
provider's `thin_walled.from_geometry`, re-exported) turns a blade section
cut by [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel)
(`BladeGeometry.section_at(z)`, an optional dependency that needs Python 3.11 or later)
into a `MidlineGeometry` and its laminates:

```python
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from onedfem.interfaces.blade.thin_walled_sections import thin_walled_from_cut

cut = BladeGeometry(stations, "2D-F-LC-0R", skin_thickness=0.003, spar_cap_thickness=0.008,
                    shear_web_thickness=0.002, pitch_axis=0.3).section_at(z)
geo = thin_walled_from_cut(cut, {"skin": skin, "cap": cap, "web": web})
analysis = geo.analysis()          # ThinWalledSectionAnalysis, hoop="deformable"
```

- Each straight segment of the cut's mid-surface becomes a wall. A spar cap is merged
  with its skin along the bond: the wall is the cap and skin stacked, cap plies inside.
- Walls find their laminate by full label (`skin_suction_surface:bay_0`), then region
  (`skin_suction_surface`), then kind (`skin`, `cap`, `web`). 1d-fem applies this rule
  itself (`region_laminates(mapping)`, which `blade_beam_job` uses) and hands the section
  model the result as a callable; the section model's own name fallback is deprecated and
  goes in its 0.22.0, so wrap a mapping you pass to `thin_walled_from_cut` directly.
- Laminates list their plies from the inside of the section out on skins and caps, and
  from the leading-edge face to the trailing-edge face on webs.
- Skin and cap laminates must match the geometry's wall thickness within 1 %
  (`thickness_tol`), since the thicknesses place the walls.
- Section coordinates are `(y, z) = (x, y)` of the blade frame (chord, thickness),
  measured from the pitch-axis point. The beam axis is the span.

`region_laminate.txt` gives the same binding as a file, by `laminate.txt` id:

```text
[Region_Laminate]
[region] [laminate_id]
skin                          1
cap                           2
web                           3
skin_suction_surface:bay_2    4
```

`parse_region_laminate_file(path)` returns `{label: laminate_id}`, which
`thin_walled_from_cut(cut, region_laminates(mapping), library)` takes with
`library = parse_laminate_file(...)`.

## Blade beam jobs from implicit-geometry-kernel

`src/onedfem/interfaces/blade/blade_beam_job.py` writes a whole cantilever job for a
`BladeGeometry`:

```python
from onedfem.interfaces.blade.blade_beam_job import blade_beam_job, blade_to_job

job = blade_beam_job("jobs/my_blade", geometry, {"skin": skin, "cap": cap, "web": web},
                     n_elements=24, kind="thin_walled",               # or "2d" with section_mesher=
                     loads={geometry.stations[-1].z: blade_to_job([0, 1e3, 0, 0, 0, 0])})
```

- **Axes.** Job axes are `X = z` (span), `Y = x` (chord), `Z = y` (flap) of the blade
  frame, so a straight blade lies along `X` and its element axes are the section axes.
  `blade_to_job` and `job_to_blade` convert vectors and force-moment 6-vectors.
- **Reference axis.** Nodes lie on the pitch axis, at the station offsets (presweep
  edgewise, prebend flapwise). A prebent or swept blade is a chain of straight elements,
  so `k_y0` and `k_z0` of `precurvature.txt` stay zero (with section jets they come from
  the jet, below). How pretwist, prebend and
  presweep map to `k_x0`, `k_y0` and `k_z0` is in
  [element_frames.md](../r/R6_element_frames.md#blade-terms).
- **Sections.** Element `e` takes the cut at its mid-span as section `e + 1`, written to
  `laminate.txt` and `section_geometry.txt` (thin-walled; equal laminates share an id)
  or to `section_mesh_2d.txt` (2D layered mesh).
- **Twist.** The cuts are already twisted, so a layout's flapwise webs stay normal to
  the rotor plane, and the `[twist]` column is not used. The twist gradient is each
  element's pretwist rate in `precurvature.txt`: `k_x0 = -(t_1 - t_0) / L` (radians per
  metre, twist nose up). Pretwisted elements are the twisting arcs of
  [element_frames.md](../r/R6_element_frames.md).
- **Supports and loads.** The root node is clamped (and its warping, for
  `LinearBenscoterBeamElement3D`). `loads` are nodal and `line_loads` per length of the
  axis (`distributed_load.txt`, sampled at span positions), both in job axes.
- Element types: `LinearTimoshenkoBeamElement3D` (default),
  `LinearEulerBernoulliBeamElement3D`, `LinearBenscoterBeamElement3D`, and their
  corotational versions (`CorotationalTimoshenkoBeamElement3D` and so on) for large
  deflection. With a corotational type the job is nonlinear static by default
  (`NONLINEAR_SETTINGS`, ten load increments), and each element is straight with its
  section frame at mid-length, so use about twice as many elements as a linear blade.

Cuts lie in planes of constant `z`, not normal to a bent axis; the difference is second
order in the axis slope.

### Sections, frames and curvature from the kernel's section jets

The geometry kernel gives a section as a probe of one blade field: `probe(field, s,
plane)` returns the *section jet* at arc length `s` along the reference axis (kernel
decisions 0041 and 0044). Pass a probe and the reference axis, and the job reads its
stations, pretwist, curvature, sections and taper from the jets:

```python
import functools
from implicit_geometry_kernel.blade import BladeField, probe, reference_axis

job = blade_beam_job("jobs/my_blade", geometry, laminates, n_elements=24,
                     probe=functools.partial(probe, BladeField(geometry)),
                     axis=reference_axis(geometry),
                     plane="z")                     # or "normal": normal to the axis
```

- **Stations by arc length.** `n_elements` are equal in `s`; `z_nodes` and `breaks` are
  span positions, converted to `s` once (`axis.arc_length`). `job.s` holds the nodes'
  arc lengths; nodes sit on the axis (`axis.point`).
- **Pretwist and curvature from the Darboux vector.** Each element reads the jet at the
  middle of its arc. The jet's Darboux vector (per metre of arc, in its frame
  `d1, d2, d3`) turned into element axes gives `k_x0`, `k_y0` and `k_z0`
  (`job.curvature`), so a prebent or swept blade is a chain of arcs that leave each
  node along the axis's tangent. `initial_curvature=False` keeps `k_y0 = k_z0 = 0`.
- **Sections on the field.** Thin-walled sections are built from the jet's
  mid-surface, every vertex on the field. On the `"normal"` plane the section's
  coordinates run along the plane's basis `u1, u2`, and the `[twist]` column of
  `element.txt` turns the element's `y` onto `u1` (`job.section_twist`).
- **Taper.** From the jet's own span rates (`jet.rates()`, per metre of arc): each
  wall's normal rate at its points (a rate at fixed `t` also slides along the wall, which
  no material point does), the velocity that meets both walls' normal rates where walls
  meet, less the rate of the point the section is measured from. A jet without
  rates (protocol below 0.3) is differenced with two jets either side of the element's
  middle.
- `kind="2d"` (with `section_mesher`) meshes the builder's walls at the jet's span position, on the `"z"` plane
  only. The kernel is read by duck typing and never imported in `src/`.

### Layered sections from layer extents

A reference design described ply by ply (a windIO blade: layers with their own span and
arc-length ranges) gives every wall segment its own stack. Pass the geometry kernel's
layer extents and a ply book's binder instead of one laminate per wall label:

```python
from implicit_geometry_kernel.blade import BladeField, probe, reference_axis
from implicit_geometry_kernel.blade.windio_blade import (blade_from_windio,
    layer_extents_from_windio, read_windio_document)
from plybook.windio import book_from_windio      # examples only: plybook is not imported in src

doc = read_windio_document("IEA-15-240-RWT.yaml")
geometry = blade_from_windio(doc)
extents, skipped = layer_extents_from_windio(doc, geometry)
book = book_from_windio(doc["materials"], doc["components"]["blade"]["structure"]["layers"])
field, axis = BladeField(geometry, refine=False), reference_axis(geometry)
job = blade_beam_job("jobs/iea15", geometry, {}, n_elements=40, taper=False,
                     laminate_for=book.laminate,
                     layers_for=lambda cut: probe(field, axis.arc_length([cut.z])[0]).layer_assignment(extents))
```

- Each cut's segments take the layer keys and thicknesses the kernel places on them
  (`layers_for(cut)`, here the layer report of the kernel's section jet at the cut's arc length, whose cut is the same builder cut), and anisotropic-section-model stacks
  them (`thin_walled.from_geometry.segment_laminates`): skins and caps keep their outer
  face on the outer mould line, webs stay centred. `laminate_for(keys, thicknesses, z)`
  returns the whole stack, innermost ply first.
- A segment that no layer reaches arrives with its wall labels and the kernel's wall
  thicknesses. A ply book has no ply of that name, so `book.laminate` refuses it; keep that
  error rather than give the segment a stand-in ply, which the blade file does not support
  (examples 29 and 30 use `_shared/windio_blade.binder`, which says which segment it is;
  bug [EX-006](../d/D10_bug_log.md#ex-006) in the D manual).
- The job's `laminate.txt` holds those offsets as numbers, with `top` in
  `[Laminate_Fixed_Surface]` for skins and caps, so ply-thickness sensitivities
  (`layup_sensitivity.txt`) keep the outer mould line, as the re-built blade does.
- A segment no extent reaches keeps its wall labels and thicknesses as keys (a capped
  skin: the cap, then the skin), so `laminate_for` must answer those too, or the extents
  must cover every wall.
- Thin-walled sections only, and `taper=False`: the taper coupling reads one laminate per
  wall label. `laminates` may be empty.
