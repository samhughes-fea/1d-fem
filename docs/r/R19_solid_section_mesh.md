# R19 · 2D section meshes and 3D materials

The 2D section solver (Giavotto, as in BECAS; see `solid_section_analysis.md`) works on a
finite-element mesh of the cross-section. This page covers its inputs: the mesh and the
materials. Code:
`anisotropic_section_model/solid/`.

## Elements

`T6` (6-node triangle) and `Q8` (8-node quadrilateral) quadratic elements, with Gmsh's
node order: corners counter-clockwise first, then the mid-side nodes. They integrate with
a degree-5 rule: 7 points on `T6`, 3 × 3 Gauss on `Q8`. Inverted or degenerate elements
are refused.

## Materials and orientation

Each element carries a `SolidMaterial`: nine orthotropic engineering constants in its own
axes. `SolidMaterial.from_ply` builds one from a thin-walled `PlyMaterial`, with
`E3 = E2`, `nu13 = nu12` and `nu23 = E2 / (2 G23) − 1`. Each element also carries two
angles:

- `alpha`: the wall direction `s` in the section, from `y` toward `z`;
- `theta`: the ply angle, from the beam axis `x` toward `s`, as in `laminate.txt`.

The material axes are then `e1 = cos θ x + sin θ s`, `e2 = −sin θ x + cos θ s` and
`e3 = n = x × s`. The stiffness in section axes is `C = T C₁₂₃ Tᵀ`, with `T` the Bond
matrix, in the Voigt order `[xx, yy, zz, yz, xz, xy]`.

The test `test_plane_stress_of_the_3d_material_is_the_ply_stiffness` condenses the
through-thickness stresses out of `C` in wall axes. It recovers the thin-walled ply's
`Q̄` for any `θ` and `α`, so the two section models put the fibres in the same place.

## Meshes

- `SectionMesh.rectangle(b, h, n_y, n_z, material)`: a solid rectangle.
- `SectionMesh.from_thin_walled(section, laminates)`: each wall of a thin-walled section
  becomes a strip of `Q8` elements, with each ply a row of elements through the thickness.
  - Each strip is its wall's mid-line length long, so the junctions count twice, as in the
    mid-line model.
  - Strips are joined at the section points: at each point the first wall listed is the
    master. The end-edge nodes of the later walls are tied into the master strip, as the
    interpolation of its nearest element (`SectionMesh.ties`).
- `SectionMesh.from_gmsh(path, groups, materials)`: a Gmsh 4.1 ASCII mesh. Each physical
  surface maps to `(material, theta, alpha)`, and its `T6` and `Q8` elements are kept. The
  mesh's `(x, y)` coordinates are the section's `(y, z)`.
- `section_mesh_2d.txt` in a job (`parse_section_mesh_2d`):

```
[Section_Node]
[section_id] [node_id] [y] [z]
[Section_Element]
[section_id] [element_id] [type] [nodes...] [material_id] [theta] [alpha]
[Solid_Material]          (optional; other material ids come from laminate.txt)
[material_id] [E1] [E2] [E3] [G12] [G13] [G23] [nu12] [nu13] [nu23] [rho]
[Section_Tie]             (optional; junction ties of SectionMesh.from_thin_walled)
[section_id] [node_id] [master_id] [coefficient]
[Section_Element_Ply]     (optional; the laminate ply of each element)
[section_id] [element_id] [laminate_id] [ply]
```

`[Section_Element_Ply]` (`SectionMesh.plies`, written for meshes made by
`SectionMesh.from_thin_walled`) names the laminate and ply (from 1 at the bottom) each
element was cut from, so that ply-angle sensitivities can turn the ply's elements together
([layup_sensitivity.md](R21_layup_sensitivity.md)).

## Meshes of blade sections from implicit-geometry-kernel

`section_mesh(cut, laminates, mesher)` (`interfaces/blade/solid_sections.py`) has the
geometry kernel mesh the material of a `SectionCut` and binds the laminates to it. This
package builds no section geometry and does not import the kernel: `mesher` is the kernel's
`implicit_geometry_kernel.mesh.section_solid_mesh`, passed in, and
`blade_beam_job(kind="2d", section_mesher=)` takes the same callable. The kernel meshes the
regions that tile the section with layered `Q8` and `T6` elements, with no overlaps and no
ties, one or more rows per ply. Each laminate's plies are sub-layers of its wall, in their
own proportions of the wall's thickness (the two thicknesses must agree within
`thickness_tol`). Cells stay hollow.

The section model's own mesher, `section_mesh_from_cut`, is deprecated
([U8](../u/U8_deprecated_element_types.md)). The two differ by 0.1 to 0.2 % in area and up to
1.4 % in stiffness, because the old one carried a cap that ends near a web on to the web's
far face. They also differ in what a ply thickness moves
([R21](R21_layup_sensitivity.md)).

For now the kernel's mesh cannot be used on some blade sections, and the job stops with an
error: the kernel refuses some blunt trailing edges. Leave out `section_mesher` for such a section to use the
section model's own mesher, which stays until the kernel's takes them all.

Element angles follow the thin-walled convention, so the same laminates give the same
plies in both models. `write_section_mesh_2d(path, {section_id: mesh})` writes
`section_mesh_2d.txt` with a `[Solid_Material]` block. No Gmsh is needed.

Checks (`tests/test_blade_beam_job.py`), on a NACA 0024 box spar with carbon caps:

- The section agrees with the thin-walled section of the same cut within 1.5 % in EA and
  both EIs.
- Ply-thickness derivatives of a job match central differences of jobs whose meshes are
  moved at the mesh's thickness velocities, on a straight and on a tapered blade. They do
  not match sections built again with a thicker skin where the skins press together at the
  trailing edge, and the job warns (known limit, bug PP-004).
