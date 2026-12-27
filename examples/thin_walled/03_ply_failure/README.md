# Example 03: ply failure margins at the Gauss points

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | the beam job and its ply failure check at every Gauss point (`ply_strength.txt`) |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | input | v0.23.0 | the four criteria and ply strengths (`ply_failure.CRITERIA`, `material_strength`), the thin-walled and 2D sections (`SectionMesh`) |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.14.0 | ply cards (`Ply`) |

## The example

The CFRP box spar of [box_spar](../01_box_spar/README.md) (0.6 × 0.3 m, 6 mm caps
`[±45, 0₈, ∓45]`, 2 mm `±45` webs, 6 m) carries a 20 kN flapwise tip force and a
5 kN·m torque. The job has a `ply_strength.txt`, so 1d-fem checks every ply against four
criteria and writes `secondary_results/ply_failure/ply_failure.csv`:

- the criteria are maximum stress, Tsai-Wu, Hashin and Puck;
- every Gauss point of every element is checked (the Gauss points of the stiffness
  integration, cached on the element objects);
- on thin-walled sections, the checks run at the bottom and top of every ply, at points
  along each wall;
- on 2D sections, the checks run at every quadrature point of the section mesh, in
  material axes. Each web stands on the face of the cap it meets, so the mesh has a
  re-entrant corner at every web foot. The stresses there are singular, so the 2D first-ply
  failure is taken **10 mm or more from every web foot** (`CORNER_ZONE`); see below.

```
python examples/thin_walled/03_ply_failure/run.py
```

It takes about 2 minutes. The strengths are carbon-epoxy values (T300/914-like): `Xt` 1500,
`Xc` 1200, `Yt` 50, `Yc` 200 and `S12` 70 MPa, with Puck's carbon parameters
`p⊥∥+ = 0.35`, `p⊥∥− = 0.30` and `p⊥⊥ = 0.25`.

Each criterion gives an **exposure** `f` that scales linearly with the load. Its reserve
factor `1 / f` is therefore the first-ply-failure load factor of this linear run, and the
margin is `1 / f − 1`.

![Exposure along the span](figures/exposure_along_span.png)

| First-ply failure | Thin-walled | 2D sections, 10 mm or more from the web feet | Mode, place (thin-walled) |
|---|---|---|---|
| Maximum stress | 7.11 × load | 7.58 × load | in-plane shear, front web |
| Tsai-Wu | 5.37 × load | 5.37 × load | rear web at the cap |
| Hashin | 6.17 × load | 6.30 × load | matrix tension, rear web |
| Puck | 5.77 × load | 5.89 × load | inter-fibre mode A, rear web |

- On thin-walled sections all four criteria put first failure at the root, in an outer `±45` ply of a web where it
  meets a cap. For Tsai-Wu, Hashin and Puck it is the rear web, where the flapwise shear and
  the torque shear flow add up. Maximum stress follows the ply shear that bending causes in
  the `±45` plies, which is nearly the same in both webs; the front web leads by a hair.
- The interactive criteria (Tsai-Wu, Hashin, Puck) fail the matrix at 5.4–6.3 times the
  load. Maximum stress, which ignores the interaction of transverse tension and shear,
  gives 7.1 to 7.6 times.
- Outside the web feet the thin-walled and 2D sections agree within 3 % for Tsai-Wu
  (0.1863 both), Hashin and Puck, and within 7 % for maximum stress, which the 2D section
  puts lower (0.132 against 0.141). On the 2D section the worst points are in the caps'
  outer `±45` plies next to the rear web, 45 to 55 mm from its foot.
- **The web foot itself is not a strength result.** The corner between a web and the cap
  face it stands on is re-entrant, and its stresses are singular: the largest exposure
  inside 10 mm of it grows as the mesh is refined (Tsai-Wu 0.42, 0.58 and 0.77 with 1, 2
  and 4 element rows per ply), and it falls to 0.24 when the web is tied into the cap
  instead (`junctions="tie"`). From 10 mm outwards every one of these meshes, and the tied
  joint, give the same exposures to within 0.004. The corner's peak at this mesh is kept in
  `summary.json` (`2d_corner`) and marked on the figures, but it should not be read as a
  load factor. Rating the joint needs a fracture or interlaminar criterion, which this
  example does not apply.

### Against a hand calculation

`hand_check` works out the rear web's worst ply at the root Gauss point without the section
provider. Classical thin-walled theory gives the wall forces: each wall is a membrane with
its laminate's axial stiffness `1 / a11`, the flapwise force gives the open-section shear
flow at the corner, `V (EA)_cap (B/2)(H/2) / EI` (33.0 kN/m), the torque adds `T / 2A`
(13.9 kN/m), and the bending moment puts the bottom of the web in tension. Classical
laminate theory then gives the ±45 ply stresses from the web's membrane compliance. Wall
bending is left out.

| Exposure at the root, rear web | By hand | 1d-fem, thin-walled | Difference |
|---|---|---|---|
| Maximum stress | 0.1421 | 0.1406 | −1.0 % |
| Tsai-Wu | 0.1880 | 0.1863 | −0.9 % |
| Hashin, matrix tension | 0.1638 | 0.1621 | −1.0 % |

The 1 % is of the size of what the hand calculation leaves out: wall bending, and how the
walls meet at the corner, which the section model keeps.

- Each two-node Timoshenko element has constant curvature, so its two Gauss points carry
  nearly the same bending stresses. The steps along the span are the exact FEA data, not
  noise.

![Root contour](figures/root_contour.png)

The section at the root Gauss point, unrolled: distance around the contour (bottom cap,
rear web, top cap, front web) against the position through the wall. Each square is one
evaluated point, coloured by its exposure, and the circle marks the worst. Top: the
thin-walled model, at the bottom and top face of every ply, at points along each wall.
Bottom: the 2D section, at every quadrature point of its mesh, placed on the nearest wall.
The shaded bands are the 10 mm round each web foot; the cross marks the largest exposure
inside them, a singular corner whose value depends on the mesh, and the circle the worst
point outside them. The figures plot every point, the corners included. The worst
thin-walled points sit where the rear web meets a cap. In the caps, the 0° plies are only at
about 0.1 of their fibre strength.

## Files

| | |
|---|---|
| `run.py` | writes and runs the two jobs, reads `ply_failure.csv`, plots |
| `summary.json` | first-ply failure per criterion and section model, and the hand check |

Method: [docs/r/R20_ply_failure.md](../../../docs/r/R20_ply_failure.md).
