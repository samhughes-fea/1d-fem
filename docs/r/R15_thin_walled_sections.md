# R15 · Thin-walled section analysis (Saint-Venant level)

`ThinWalledSectionAnalysis` turns a thin-walled section (walls of laminates, see [thin_walled_section_walls.md](R16_thin_walled_walls.md)) into the fully coupled 6 × 6 Timoshenko section stiffness, plus the shear centre, tension centre, torsional warping, the Vlasov warping stiffness \(E\Gamma\) and mass properties.

Code: `anisotropic_section_model/thin_walled/section_analysis.py`. Derivation: [../proofs/section/saint_venant_thin_walled.md](proofs/section/saint_venant_thin_walled.md).

## What it solves

The Giavotto (1983) Saint-Venant problem, restricted to thin-wall kinematics:

- The section moves in its own plane as a frame: its walls stretch and bend along \(s\) and
  stay joined at the section points. The option `hoop="free"` keeps it rigid instead.
- Each wall warps out of plane by \(w(s)\) and follows Kirchhoff plate kinematics through its thickness.
- Warping is solved for, not assumed. Open branches, closed cells and any number of cells all come out of the same equations, with no cuts, Bredt loops or shear-flow bookkeeping.
- All couplings from the wall laminates are kept: extension-twist, bending-twist, extension-shear, bending-shear.

## Conventions

Right-handed axes, rotations by the right-hand rule. The section lies in the \((y, z)\) plane and the beam axis is \(x\). Results are about the coordinate origin of the section geometry.

| Index | Strain | Definition | Force | Definition |
|---|---|---|---|---|
| 0 | \(\varepsilon\) | \(u'\) | \(N\) | \(\int\sigma\) |
| 1 | \(\kappa_y\) | \(\theta_y'\) | \(M_y\) | \(\int z\sigma\) |
| 2 | \(\kappa_z\) | \(\theta_z'\) | \(M_z\) | \(-\int y\sigma\) |
| 3 | \(\gamma_{xy}\) | \(v' - \theta_z\) | \(V_y\) | \(\int\tau_{xy}\) |
| 4 | \(\gamma_{xz}\) | \(w' + \theta_y\) | \(V_z\) | \(\int\tau_{xz}\) |
| 5 | \(\phi\) | \(\theta_x'\) | \(T\) | \(\int(y\tau_{xz} - z\tau_{xy})\) |

The axial displacement is \(u_x = u - y\theta_z + z\theta_y + \text{warping}\). The row order matches the element Voigt order \([\varepsilon_x, \kappa_y, \kappa_z, \gamma_{xy}, \gamma_{xz}, \phi_x]\). The signs of \(\theta_y\) and \(\gamma_{xz}\) are the right-hand ones. The next PR maps them onto each element's own convention.

## Wall strains

The strains below are those of a section rigid in its plane; the movement in the plane adds
to them (the derivation is in anisotropic-section-model, decision 0010 and its reference
pages). On a straight wall with tangent \(\mathbf t\), normal \(\mathbf n = (-t_z, t_y)\), \(h = y t_z - z t_y\) and \(r_n = y n_z - z n_y\):

\[
\begin{aligned}
\varepsilon_{xx} &= \varepsilon + z\kappa_y - y\kappa_z + \partial_x w \\
\gamma_{xs} &= t_y\gamma_{xy} + t_z\gamma_{xz} + h\phi + \partial_s w \\
\kappa_{xx} &= n_z\kappa_y - n_y\kappa_z - (n_y\gamma_{xy}' + n_z\gamma_{xz}' + r_n\phi') \\
\kappa_{xs} &= -2\phi
\end{aligned}
\]

- The bracket in \(\kappa_{xx}\) is the wall bending caused by transverse shear strain that varies along the beam. It is how the walls carry Kirchhoff transverse shear \(Q_x = \partial M_{xx}/\partial x\).
- \(\kappa_{xs} = -2\phi\) is the wall's own twisting. It gives the open-wall torsion term \(\sum G L t^3/3\).

## Wall law: hoop options

| `hoop` | Hoop force \(N_{ss}\) | Hoop curvature \(\kappa_{ss}\) | Use |
|---|---|---|---|
| `"deformable"` (default) | from the frame's equilibrium | from the frame's equilibrium | the section deforms in its own plane; full wall `ABD`, continuous walls |
| `"free"` | 0 | free (\(M_{ss}=0\)) | Saint-Venant: walls bend freely in \(s\); the textbook thin-wall values such as \(Et^3/12\) |
| `"restrained"` | 0 | 0 | the section keeps its shape, so walls do not bend in \(s\); plate stiffnesses such as \(Et^3/12(1-\nu^2)\). GBT sections always use it |

The default is `"deformable"`, because a section does deform when a shear force acts: the
Poisson bending of its walls changes along the beam, and the walls push on each other at the
corners. Leaving that out makes the rigid options too stiff in shear. In
anisotropic-section-model's benchmark of a two-cell box in ten layups, the deformable section
is within 2.3 % of a 2D solid section on every shear stiffness, where `"free"` is up to 136 % too
stiff on ±45° walls and more than 20 times on an unbalanced layup. `EA` and the bending
stiffnesses of balanced thin-walled sections change little. The walls carry no core
shear, so a sandwich section stays somewhat stiff in torsion (up to 4.6 % against OpenSG).

`"free"` was the default until the section model gained the deformable one. It is the textbook
rigid section, and it still gives hand formulas such as shear flow \(VQ/I\) for a section held
in shape without holding its wall bending. Choose `"restrained"` for a section held in shape by
diaphragms, ribs or close end constraints. GBT cross-section modes carry the hoop
bending themselves, so sections used by GBT elements are analysed restrained.

## Discretisation

- Cubic Lagrange elements for \(w\) along each wall, shared at section points, with 5-point Gauss integration.
- On straight walls the exact warping is at most cubic for the forces used here, so **one element per wall is exact**. The tests check that refining (`n_sub`) changes nothing.
- Curved walls are represented by more straight walls.

## Outputs

| Attribute | Meaning |
|---|---|
| `stiffness` | 6 × 6 Timoshenko stiffness \(\mathbf F = \mathbf K\boldsymbol\psi\) |
| `flexibility` | its inverse, built directly from complementary energy |
| `classical_stiffness` | 4 × 4 for \([\varepsilon, \kappa_y, \kappa_z, \phi]\) (shear-rigid: Euler-Bernoulli with Saint-Venant torsion) |
| `shear_centre` | point where a transverse force causes no twist |
| `tension_centre` | point where an axial force causes no bending |
| `warping_constant` | \(E\Gamma\): primary and secondary (through-thickness) warping, warping about the shear centre and orthogonal to extension and bending |
| `point_warping()` | torsional warping \(\omega\) at each section point |
| `mass_properties` | mass per length, mass centre, mass moments of inertia (through-thickness distribution exact) |
| `wall_strains(F)` | wall strains at the Gauss points for section forces \(\mathbf F\) |

`stiffness_about(K, y0, z0)` moves a stiffness to another reference point. `section_analyses_from_files` builds one analysis per section from `laminate.txt` and `section_geometry.txt`.

## Verification

All checks are in `tests/test_thin_walled_section_analysis.py`.

| Check | Reference | Agreement |
|---|---|---|
| Polygonal tube EA, EI, GJ | exact thin-wall line integrals, Bredt plus \(GLt^3/3\) | 1e-10 |
| Tube shear stiffness | \(G\pi R t\) (coefficient 1/2) | 2e-3 (polygon vs circle) |
| Box with two thicknesses: GJ, EI | Bredt with \(\oint ds/t\), line integrals | 1e-10 |
| I-beam GJ, \(E\Gamma\) | \(\sum Gbt^3/3\); \(t_fb^3h^2/24 + t_f^3b^3/72 + t_w^3h^3/144\) | 1e-10 |
| I-beam shear stiffness \(V_z\) | complementary energy of the classical shear flow | 1e-4 (wall-thickness terms) |
| Channel shear centre and centroid | \(3b^2/(h+6b)\), \(b^2/(h+2b)\) | 1e-6 |
| CUS tube extension-twist | \(EA = P A_{11}^*\), \(K_{\varepsilon\phi} = 2A_e A_{16}^*\), \(GJ = 4A_e^2A_{66}^*/P\) | 1e-10 |
| Translation and rotation of the geometry | rigid transformation of the strains | 1e-7 |
| Mirror-symmetric section and layup | no couplings | 1e-10 |
| Wall resultants | \(\int \mathbf Z^\top\mathbf K\mathbf e_w\,ds = \mathbf F\) | 1e-8 |

## Taper coupling

A beam whose walls are inclined to its axis, \(\mathbf r' = d\mathbf r/dx \ne 0\), carries
part of its shear force in the walls' axial stress (the Resal effect). With the fibre strain
\(\varepsilon_f = \varepsilon + z\kappa_y - y\kappa_z + y'\gamma_{xy} + z'\gamma_{xz}\) and
the walls' axial membrane stiffness \(A\) (hoop free), the section stiffness gains

\[
\mathbf C = \oint A\,\mathbf f\,\mathbf r'^{\top} ds,\qquad
\mathbf Q = \oint A\,\mathbf r'\mathbf r'^{\top} ds,\qquad
\mathbf f = (1,\ z,\ -y),
\tag{R15.1}
\]

\(\mathbf C\) coupling \((\varepsilon, \kappa_y, \kappa_z)\) with \((\gamma_{xy}, \gamma_{xz})\) and
\(\mathbf Q\) added to the shear block (the section model's `thin_walled.taper`;
`section_taper.txt`, [U6](../u/U6_thin_walled_section_input.md)). `blade_beam_job` takes
\(\mathbf r'\) from two cuts a thousandth of the element either side of its middle. With one
laminate per wall label they are the section model's `section_taper_from_geometry`; with one
laminate per wall segment (`laminate_for`) each wall's \(A\) is that of the element's own stack
and \(\mathbf r'\) comes from the layered cuts (`_layered_taper`), so (R15.1) is split by the
laminates of `laminate.txt`, \(\mathbf C = \sum_l A_l \mathbf C_l\).

**Its error.** (R15.1) keeps the section's shape and is first order in the walls' slope. The slope
alone does not say how large the error is; how much the coupling changes the result does. On 20
steep made-up tubes held in shape by rings, beam against shell under self weight (the section
model's R9 section 3.9, its SM-042), the coupling's error was:

| The coupling changes the deflection by | Error left, against the shell |
|---|---|
| less than 10 % | up to 7 % |
| 10 to 25 % | up to 15 % |
| more than 25 % | up to 28 % |

These are findings on one family of tubes, not a bound. **Run the beam with and without the
coupling (`taper=False`) and use a shell model where the two differ by more than a tenth.** A job
whose elements change chord by more than 0.75 m per metre of span warns (`TAPER_CHORD_RATE`);
that is only a trigger, and below it the coupling is not known to be good. A tube with nothing
to hold its shape deflects more than either says (1.5 times edgewise at a chord slope of 0.68,
the section model's R9 section 3.9); it needs distortion modes or a shell.

**Code-to-code check** (reference: shell models made outside this repository, whose sections are
held in shape; not stored here). Made-up elliptical tubes of chord \(W\) and depth \(H\), clamped at \(x = 0\),
isotropic (\(E\) = 70 GPa, \(\nu = 0\), 2700 kg/m³), under self weight. Walls are strips by the
ellipse angle \(a\) (\(y = \tfrac W2\cos a\), \(z = \tfrac H2\sin a\)): caps where
\(|\cos a| < 0.35\), edges where \(|\cos a| > 0.85\), skin elsewhere, 48 straight walls at equal
steps of \(a\), each with the value at its middle. Ramps are \(r + (m - r)\,u^2(3 - 2u)\).

- **Tube A**, 18 m: \(W = H\) = 0.8 m to 1.6 m; the ramp to \(W\) = 1.7 m, \(H\) = 0.6 m at 3.6 m;
  linear to 0.6 m by 0.12 m at the tip. Skin 6 mm, edges 12 mm, caps 24 mm. Chord slope up to 0.675.
- **Tube B**, 9 m: a circle of 0.8 m to 0.6 m; the ramp to 1.6 m by 0.4 m at 2 m; linear to 0.6 m
  by 0.1 m. Skin 30 mm, edges 60 mm, caps 120 mm. Chord slope up to 0.86, depth slope up to 0.43.

Timoshenko elements on the hand-written sections (0.1 to 0.5 m long; halving them moves the
quotients by 1e-3 at most), deflection at 20 % of span:

| Tube, direction | Beam with over without coupling, here | The same quotient, outside check | Beam with coupling over shell |
|---|---|---|---|
| A, edgewise | 1.038 | 1.038 (its beam over shell: 0.973 without, 1.010 with) | 1.010 |
| A, flapwise | 0.968 | 0.968 (1.014 without, 0.982 with) | 0.982 |
| B, edgewise | 1.121 | not given | not given |
| B, flapwise | 0.735 | 0.735 | not restated here |

Both tubes are reproduced to three figures (the outside check's beam of tube B first had too few
stations, none at 20 % of span; refined, it gives 0.735 too). Tube B is a known limit, in the
theory, not the code: the coupling changes its flapwise deflection by 27 %, in the range where
the table above found errors of up to 28 %, so a shell is needed there.

| Check | Kind | Reference | Tolerance, why |
|---|---|---|---|
| Layered job without layer extents against the label job (`test_layered_taper_without_extents_is_the_label_taper`) | equations | the section model's `section_taper_from_geometry` on the same loft | 1e-12 of the largest entry: the same walls, stacks and cuts, numbered otherwise, so round-off only |
| Split rebuilds the rows, \(\mathbf C, \mathbf Q = \sum_l A_l(\cdot)_l\) over `laminate.txt` (`test_layered_taper_split_names_the_job_laminates`) | equations | (R15.1) term by term | 1e-12 of the largest entry: the same sum in another order |
| Skin-ply angle derivatives of a tapered layered job (`test_layered_taper_angle_sensitivities_match_re_built_blades`) | numerics | central differences of jobs built again, h = 1e-3 degree | 1e-5 relative: truncation about 1e-7 and round-off about 1e-9; a split naming other laminates moves them by 0.7 % or more |

## Limits

- Thin walls only: walls are Kirchhoff plates, and the wall transverse shear stiffness \(\mathbf H\) is not used here. A wall's own transverse shear would add boundary layers about \(t/3\) wide at free edges and junctions, which would need graded meshes. Thick walls and through-thickness stresses are left to the 2D section solver (PRs 14–16).
- Straight walls. Curvature within a wall is represented by splitting it.
- Saint-Venant level: free warping. Restrained warping (Benscoter, Vlasov) and section distortion (GBT) come in later PRs and build on `torsion_warping`.

Sensitivities of beam responses to ply angles and thicknesses: [layup_sensitivity.md](R21_layup_sensitivity.md).
