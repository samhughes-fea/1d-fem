# Example 21: rolling a cantilever into a circle

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | nonlinear static jobs with GEBT, corotational and `GeometricallyExactShearDeformable` elements; isotropic `section.txt` |

## The example

A straight cantilever (`L = 1`, square section of side 0.1, `E = 1e7`) carries a tip
moment `M`. It bends into an arc of curvature `M / EI`, and at `M = 2π EI / L` it closes
into a full circle with its tip back on the root. The exact tip of a beam that carries the
moment without stretching or shearing is

```
x = (EI / M) sin(M L / EI),   z = (EI / M) (1 − cos(M L / EI)),   rotation = M L / EI
```

The benchmark separates the elements that carry finite rotations from those that do not.
Each element type runs as nonlinear static jobs at five moments, from an eighth of the
circle to all of it, in load steps of a sixteenth of the full moment, on 16 elements:

- `GEBTUnshearableBeamElement3D`, geometrically exact and unshearable;
- `CorotationalEulerBernoulliBeamElement3D` and `CorotationalTimoshenkoBeamElement3D`;
- `GeometricallyExactShearDeformableBeam3D`. Despite its name, this element still runs the
  Total Lagrangian Timoshenko weak form (`docs/r/R9_large_rotation.md`,
  `docs/r/R12_geometrically_exact_beam.md`). It is shown here to mark where that
  formulation stops following the arc.

`run.py` reads each job's `logs/newton_history.csv` and refuses a job whose last converged
increment is not the full load (#191).

```
python examples/large_rotation/21_roll_up_cantilever/run.py
```

About 2.5 minutes, so `run_all.py` runs it in the slow lane.

![Roll-up](figures/roll_up_cantilever.png)

## Results

| M / (2π EI / L) | GEBT | corotational EB | corotational Timoshenko | `GeometricallyExactShearDeformable` |
|---:|---:|---:|---:|---:|
| 0.125 | 0.010 % | 0.001 % | 0.001 % | 3.3 % |
| 0.25 | 0.036 % | 0.009 % | 0.009 % | 17 % |
| 0.5 | 0.10 % | 0.059 % | 0.059 % | 60 % |
| 0.75 | 0.11 % | 0.14 % | 0.14 % | 91 % |
| 1 | 4 × 10⁻¹¹ % | 0.20 % | 0.20 % | 95 % |

The table gives the distance between the tip and the exact tip, divided by `L`.

The GEBT and corotational elements roll the beam into the full circle. GEBT gets the tip
rotation exactly at every moment, and at the full circle its tip returns to the root.
There its nodes lie on the exact circle; between the end points the arc of 16 elements is
0.1 % of `L` out. The corotational elements carry the beam as a polygon of chords and
leave the tip 0.2 % of `L` short of closing the circle. That error falls by 16 for each
halving of the elements (right panel): 3 % of `L` with 8 elements and 0.0125 % with 32.
The Euler-Bernoulli and Timoshenko versions agree to round-off, because a pure moment
leaves no shear.

`GeometricallyExactShearDeformableBeam3D` turns its tip by the right angle at every moment,
which the middle panel shows, but follows the arc only for small rotations: it takes the
section's rotation as linear, so its nodes are in the wrong place. The tip is 0.002 % of `L`
out at a hundredth of the circle's moment (0.063 rad), 0.25 % at a twentieth and 1.8 % at a
tenth (0.63 rad; a separate check of those three moments, not run by the script). Newton
converges at every step, so nothing in the job flags the wrong answer. Until the bug
[EL-006](/docs/d/D10_bug_log.md#el-006) was fixed its tip rotation was wrong as well.
Use the GEBT or corotational elements for finite rotations until the native
weak form of R12 is in place.

**The mesh warning is expected.** The job logs that its mesh may be too coarse (EL-013):
an element's measure reaches 0.85 on the 16 corotational elements, and more on 8, over the 0.5 of [R9](../../../docs/r/R9_large_rotation.md#mesh-for-slender-beams).
The mesh is still fine enough for this comparison: the tip is within 0.2 % of `L` of the exact circle,
and within 0.0125 % on 32 elements, which stay below the limit.
