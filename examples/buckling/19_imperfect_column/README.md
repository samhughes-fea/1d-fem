# Example 19: an imperfect column

## Repositories used

| Repository | Role | Version | What the example takes from it |
|---|---|---|---|
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | model | this checkout | nonlinear static jobs with corotational Euler-Bernoulli elements on a bowed grid; a linear buckling job; isotropic `section.txt` |

## The example

A pin-ended aluminium column (`L = 1 m`, 20 mm square, `E = 70 GPa`) is made with a
stress-free bow `w0 sin(πx/L)`, with `w0 = L/500`, and compressed by an end load `P`.
Linear theory gives the midspan deflection of this bow as

```
w(L/2) = w0 / (1 − P/P_e),   P_e = π² EI / L²
```

1. **Amplification.** One nonlinear static job per load, from 0.1 to 0.95 `P_e`, on 32
   corotational Euler-Bernoulli elements whose nodes sit on the bow. Two references:
   - the extensible elastica of the bowed rod, solved by shooting in the example. Its
     stress-free curvature is the bow's; under load its curvature is `κ₀ − P z / EI`
     and its axial strain is `−P cos θ / EA`;
   - linear theory, `1 / (1 − P/P_e)`.
2. **Southwell plot.** The extra midspan deflection `d`, divided by `P`, is a straight line
   in `d` of slope `1 / P_cr` (Southwell 1932). This is the standard way to read a buckling
   load off a test of an imperfect column. The line fitted to the computed points is
   compared with Euler's load, and with a linear buckling job on the straight column.

The bow here is geometry: the elements are stress-free on it. A nonlinear buckling job's
`imperfection_scale` is different (`docs/u/U13_nonlinear_buckling.md`). It only seeds
Newton's starting displacement with a buckling mode, and a column below its buckling load
returns from that start to the straight state.

`run.py` reads each job's `logs/newton_history.csv` and refuses a job whose last converged
increment is not the full load (#191).

```
python examples/buckling/19_imperfect_column/run.py
```

About 80 seconds, so `run_all.py` runs it in the slow lane.

![Imperfect column](figures/imperfect_column.png)

## Results

| P / P_e | 1d-fem w / w0 | elastica | linear theory |
|---:|---:|---:|---:|
| 0.1 | 1.1110 | 1.1111 | 1.1111 |
| 0.5 | 1.9985 | 1.9993 | 2.0000 |
| 0.8 | 4.9876 | 4.9909 | 5.0000 |
| 0.9 | 9.9175 | 9.9247 | 10.000 |
| 0.95 | 19.175 | 19.191 | 20.000 |

1d-fem follows the elastica within 0.084 % at every load. Most of what remains comes from
the mesh: the nodes sit on the bow, but the stress-free elements are its chords.

Linear theory holds to 0.07 % up to `P_e / 2`. Near the buckling load it overestimates the
deflection, by 4 % at 0.95 `P_e`, where the midspan has moved `L/26`. That is the
stiffening of the elastica at finite deflection.

The buckling job on the straight column gives Euler's load to 1.3 × 10⁻⁷. The Southwell line
through the ten computed points gives 9232 N, 0.22 % above Euler's 9212 N, and its
intercept gives back the bow, 2.008 mm (2.000 mm). The small excess is the same elastica
stiffening, which the points near `P_e` carry into the fit.
