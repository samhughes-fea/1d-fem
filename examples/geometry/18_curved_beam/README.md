# Example 18: curved beams

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | static jobs with curved Timoshenko elements (`precurvature.txt`, with and without the Winkler correction `[winkler]`); isotropic `section.txt` |

## The example

`precurvature.txt` makes an element an arc. With `k_z0 = 1/R` it curves in its own x-y
plane, and the element is formed from its chain of straight sub-elements
(`docs/r/R6_element_frames.md`). The optional fifth column `[winkler]` chooses whether
the section also takes the curvature: on a curved axis the inner fibres are shorter than
the outer ones, so a thick bar is stiffer in bending than its straight section suggests.

1. **Thick quarter-circle bar under a tip moment.** Radius 1 m, 0.1 m wide, depth `h`
   from `R/h = 1.5` to 20, 16 elements. With `[winkler] 1` the exact tip rotation is
   Winkler-Bach's `M L / (E A e R)`, where `e` is the distance from the centroid to the
   neutral axis. With `[winkler] 0` it is the straight beam's `M L / EI`.
2. **Quarter-circle cantilever loaded out of its plane.** A 20 mm square section, radius
   1 m, a 10 N tip force normal to the plane, `[winkler] 0`. The arc bends and twists at
   once, and Castigliano's theorem gives the tip deflection exactly:

   ```
   δ = P R³ (π / (4 EI) + (3π/4 − 2) / GJ) + P R π / (2 κ G A)
   ```

   Here 58 % of it comes from bending, 42 % from torsion and 0.01 % from shear.

```
python examples/geometry/18_curved_beam/run.py
```

![Curved beams](figures/curved_beam.png)

## Results

| R / h | Winkler-Bach / straight | `[winkler] 1` against Winkler-Bach | `[winkler] 0` against `M L / EI` |
|---:|---:|---:|---:|
| 1.5 | 0.9695 | −0.0005 % | −0.0006 % |
| 2 | 0.9831 | −0.0006 % | −0.0006 % |
| 5 | 0.9973 | −0.0006 % | −0.0006 % |
| 20 | 0.9998 | −0.0006 % | −0.0006 % |

The correction matters below `R/h ≈ 5`. At `R/h = 1.5` the straight section overstates the
rotation by 3 %; with the correction, 1d-fem follows Winkler-Bach to 6 × 10⁻⁶ at every
depth.

The out-of-plane quarter circle converges to Castigliano as `h²` (right panel): −0.074 %
with 4 elements and −0.0012 % with 32. Run with `[winkler] 1`, the same ring is about
3 × 10⁻⁵ stiffer, which is the correction `(a/R)²/15` of its 20 mm section. That
correction is real, so the comparison with the thin-beam formula uses `[winkler] 0`. The
middle panel shows the deflection and the twist about the arc's tangent along the arc,
each drawn as the element's shape-function field.

`[winkler] 2`, which solves a 2D section again on the curved beam, is not used here: it
needs a meshed section (`section_mesh_2d.txt`). `tests/test_winkler_curvature.py` checks
the section integrals.
