# Blade-like sections against closed forms and a CalculiX prism

The thin-walled section (`thin_walled_from_cut`) and the 2D layered section (`section_mesh`
with the geometry kernel's mesher) of three public shapes of 1 m chord. The geometry kernel cuts
and meshes them, and `sections.py` holds their made-up layups:

| Section | Outline | Walls |
|---|---|---|
| `tube` | circle | 20 mm, isotropic |
| `spar` | NACA 0024, webs at 18 and 48 % chord | 6 mm glass skin, 12 mm carbon caps, 4 mm foam webs |
| `thick_skin` | the same | 20 mm skins, which close on each other well before the trailing edge |

`make_reference.py` extrudes the 2D mesh into CalculiX `C3D20R` bricks (`C3D15` wedges for its
triangles) and fits the 6 × 6 from the strain energy of the middle bricks, with the prism deck of
`validation/iea15mw_sections/prism.py`. CalculiX 2.21 runs on one thread, up to about five
minutes a case:

```
PYTHONPATH=src python verification/blade_section_prism/make_reference.py
```

## Results

- **Tube.** The 2D section is within 1e-5 of the closed form and of the prism in every term of the
  6 × 6. The thin-walled section is within 4e-4; its EI leaves out the wall's own thickness term.
- **2D against thin-walled.** The 2D caps end on the webs' inner faces and the thin-walled ones on
  the webs' mid-lines, so the 2D section holds 1.3 % less carbon. Differences of the 2D section:

  | Section | EA | EI flap | EI edge | GJ |
  |---|---|---|---|---|
  | `spar` | −1.2 % | −1.2 % | −1.0 % | −0.2 % |
  | `spar`, carbon matched | 0.0 % | +0.1 % | −0.5 % | −0.1 % |
  | `thick_skin` | −1.0 % | −1.0 % | −0.4 % | +1.3 % |
  | `thick_skin`, carbon matched | −0.1 % | 0.0 % | −0.2 % | +1.4 % |

- **End restraint.** The 2D section warps freely. The prism's clamped root and rigid tip restrain
  the warping, which stiffens a short prism. Effective stiffness of the `spar` prism (from the
  diagonal of its flexibility) against the 2D section:

  | Prism length | N | M flap | M edge | V edge | V flap | T |
  |---|---|---|---|---|---|---|
  | 0.5 chord | +0.6 % | +1.1 % | +1.5 % | +10.6 % | +29.0 % | +4.3 % |
  | 2 chords | 0.0 % | 0.0 % | −0.1 % | +0.1 % | −0.9 % | −0.1 % |

## Stresses

The `spar` section under a flapwise shear of 10 kN five chords outboard and a torque of 5 kN m, on
a mesh with two rows per ply and 20 mm elements. `make_stress_reference.py` extrudes that mesh into
fully integrated `C3D20` bricks, six chords long and 72 along (about ten minutes).

| Check | Kind | Reference | Difference | Bound, and why |
|---|---|---|---|---|
| Mean axial stress of a cap | code to code | the prism, same mesh | 0.01 % | 0.05 %: the prism's bricks and ends |
| Mean axial stress of a cap, carbon matched | numerics | the thin-walled section | 0.03 % | 0.3 %, as for EA and EI |
| Interlaminar shear on the cap-to-skin interfaces | code to code | the prism, at the same points | 1.6 % of the largest | 3 %: the prism's brick length |
| Mean interlaminar shear on one interface | numerics | elements of 10 mm | 0.8 % | 1.5 %: the mesh |

- **Cap stress.** The 2D section's is 1.2 % above the thin-walled section's, because its caps hold
  less carbon.
- **Interlaminar shear.** Compared more than two cap thicknesses (24 mm) from the
  ends of the caps. At an end a web, the skin and the cap meet, and the elastic shear is singular: its peak grows from 1.3 to 2.6 MPa as
  the elements go from 40 to 5 mm, while the mean away from the ends stays within 3 %. The peak
  is therefore not checked and is not a strength result.
- **The prism's length matters.** The largest shear difference is 22 % with a prism of two chords,
  12 % with three and 5 % with four: with foam webs the ends reach far. At six chords it is 2.6 %
  with 36 bricks along and 1.6 % with 72.

`tests/test_blade_section_models.py` and `tests/test_blade_section_stresses.py` hold the bounds. The checks compare models with each other,
not with measurements.
