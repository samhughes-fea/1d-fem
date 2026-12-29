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

`tests/test_blade_section_models.py` holds the bounds. The checks compare models with each other,
not with measurements.
