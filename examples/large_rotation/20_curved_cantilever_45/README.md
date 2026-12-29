# Example 20: the 45-degree bend

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | nonlinear static jobs with curved corotational Timoshenko elements (`precurvature.txt`, `[winkler] 0`); isotropic `section.txt` |

## The example

Bathe and Bolourchi's curved cantilever: an eighth of a circle, radius 100, unit square
section, `E = 1e7`, `ν = 0`, clamped at one end and loaded at the other by a force `P`
normal to its plane, up to `P = 600` (`P R² / EI = 7.2`). The beam bends and twists
through large rotations. Each `CorotationalTimoshenkoBeamElement3D` is curved by
`precurvature.txt` (`k_z0 = 1/R`) and is stress-free on its arc
(`docs/r/R6_element_frames.md`, `docs/r/R9_large_rotation.md`). The torsional stiffness
is `GJ = EI`, as in Simo and Vu-Quoc (1986).

The benchmark has no closed form. Table 8 of Ferreira et al. (2024,
[arXiv:2412.09146](https://arxiv.org/abs/2412.09146)) lists the tip position at `P = 300`
and 600 from ten published solutions and adds a converged shooting solution of the
Cosserat rod. This example solves the same rod by shooting at every load
(`cosserat_tips` in `run.py`: the section force is `(0, 0, P)` everywhere, so the unknowns
are the three root moments), checks that it reproduces Table 8's shooting values, and
uses it as the reference.

Every load is its own job with 50-unit load increments. `run.py` reads each job's
`logs/newton_history.csv` and refuses a result whose last converged increment is not the
full load.

```
python examples/large_rotation/20_curved_cantilever_45/run.py
```

About 1.5 minutes, so `run_all.py` runs it in the slow lane.

![The 45-degree bend](figures/curved_cantilever_45.png)

## Results

| P | 1d-fem tip (x, y, z), 32 elements | Cosserat rod by shooting | difference / R |
|---:|---|---|---:|
| 100 | 68.576, 28.011, 17.769 | 68.576, 28.011, 17.770 | 0.0008 % |
| 200 | 63.852, 25.209, 31.186 | 63.851, 25.208, 31.190 | 0.004 % |
| 300 | 58.782, 22.246, 40.186 | 58.779, 22.245, 40.192 | 0.007 % |
| 400 | 54.252, 19.647, 46.217 | 54.246, 19.644, 46.226 | 0.011 % |
| 500 | 50.403, 17.480, 50.414 | 50.395, 17.476, 50.425 | 0.014 % |
| 600 | 47.161, 15.690, 53.462 | 47.150, 15.685, 53.475 | 0.018 % |

`x` is along the tangent at the root, `y` towards the centre of the arc and `z` along the
load. The shooting solution matches Table 8's (rounded to 0.01) within 0.007 % of R.

At `P = 600` the error falls from 3.5 % of R with 8 elements to 0.29 % with 16 and
0.018 % with 32. The published solutions spread over 1.2 % of R at `P = 300` and 0.47 % at
`P = 600`; 16 elements are already inside that spread.

The torsion constant matters at this level. With the square's own `J = 0.1406` instead of
`GJ = EI`, the tip at `P = 600` moves by 0.3 % of R, to about (46.90, 15.56, 53.61). That is
close to some of the published values, so part of the published spread is the choice of
`J`, not the method.

**The mesh warning is expected.** The job logs that its mesh may be too coarse (EL-013):
an element's measure reaches 0.7 on the 32 elements, and more on the coarser meshes of the study, over the 0.5 of [R9](../../../docs/r/R9_large_rotation.md#mesh-for-slender-beams).
The mesh is still fine enough: the tip is within 0.02 % of `R` of the independent rod solution.
