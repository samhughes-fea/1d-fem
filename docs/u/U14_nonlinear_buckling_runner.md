# U14 · Nonlinear buckling runner

## Status

[`NonlinearBucklingSimulationRunner`](../../src/onedfem/simulation_runner/buckling/nonlinear_buckling_simulation.py) runs load control or Crisfield arc length through limit points ([U13](U13_nonlinear_buckling.md)). It does not switch branches at bifurcation points.

## Dispatch

When **`[Type] buckling`** (or legacy modal buckling) and **`[Buckling]`** contains **`nonlinear_buckling = true`**, [`process_job`](../../src/onedfem/workflow_orchestrator/run_job.py) instantiates **`NonlinearBucklingSimulationRunner`** instead of [`LinearBucklingSimulationRunner`](../../src/onedfem/simulation_runner/buckling/buckling_simulation.py).

Default is **`nonlinear_buckling = false`**: unchanged **linearized** buckling (generalized eigenproblem on **K** and **K_g** after prestress) via **`LinearBucklingSimulationRunner`** / [`VibrationBucklingBackend`](../../src/onedfem/simulation_runner/spectral/vibration_buckling_backend.py).

## Relationship to nonlinear static prestress

**`buckling_prestress = nonlinear_static`** still refers to **how prestress displacements U are obtained** for **linear** buckling. It is **not** the same switch as **`nonlinear_buckling = true`**.

## Behaviour

`run()` builds a nonlinear static runner on the job's mesh and supports, then traces the path by load control or arc length and writes the history, the displacements and a summary ([U13](U13_nonlinear_buckling.md#primary-outputs)).

## Follow-up

- Primary results layout and `primary_artifacts.json` parity with linear buckling.
- Branch switching at bifurcation points.
