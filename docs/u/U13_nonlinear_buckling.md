# U13 · Nonlinear buckling continuation

This document defines the contract for nonlinear buckling continuation routed through [`NonlinearBucklingSimulationRunner`](../../src/onedfem/simulation_runner/buckling/nonlinear_buckling_simulation.py).

## Status

- **Load control.** Newton at each load factor of the schedule, each from the last converged state.
- **Arc length.** Crisfield's method with a bordered corrector ([`arc_length_step`](../../src/onedfem/processing/common/nonlinear_equilibrium.py)): it passes limit points, so it traces snap-through and the falling branch after a load maximum.
- Not supported: branch switching at bifurcation points, automatic bifurcation detection, and snap-back in the displacement measure the constraint uses beyond what the cylindrical constraint follows.

## Settings

Use [`[Buckling]`](../../jobs/job_smoke_buckling/simulation_settings.txt) with:

- `nonlinear_buckling = true`
- `continuation_method = load_control` (default) or `arc_length`
- `num_increments = <int>`: load-control increments, or the largest number of arc-length steps
- `load_factors = a, b, c, ...` (optional explicit schedule). Arc length stops once the load factor passes the last one (1 by default).
- `arc_length_radius = <float>`: the arc length Δl, in the units of the displacement vector (required for `arc_length`)
- `arc_length_alpha_scale = <float>`: ψ in the constraint below; 0 (default) is the cylindrical constraint
- `arc_length_max_cuts = <int>`: how many times a step that fails is retried with half the radius (default 8)
- `imperfection_source = linear_buckling`, `imperfection_mode_index = <int>`, `imperfection_scale = <float>`
- `line_search = true|false`, `line_search_max_backtracks = <int>`, `line_search_shrink = <float>` (load control)

Newton tolerances (`tolerance`, `relative_tolerance`, `tolerance_delta_u`, `max_iterations`) come from [`[Newton]`](../../jobs/job_test_n25_nonlinear_eb/simulation_settings.txt). Supports come from the job's `prescribed_displacement.txt`; arc length refuses non-zero prescribed displacements.

## Arc length

Each step from the converged state `(U_n, λ_n)` finds `(ΔU, Δλ)` with

```
ΔUᵀ ΔU + ψ² Δλ² F_refᵀ F_ref = Δl²,      λ F_ref − F_int(U_n + ΔU) = 0,
```

where `F_ref` is the job's load at λ = 1 on the free DOFs.

- **Predictor.** Along the tangent `δu_t = K_T⁻¹ F_ref`, with the sign that continues the previous increment (positive on the first step).
- **Corrector.** Each iteration solves `K_T δu_R = R` and `K_T δu_t = F_ref` on one LU factorisation. It sets `δu = δu_R + δλ δu_t`, takes `δλ` from the quadratic constraint, and keeps the root that turns least from the current increment.
- **Convergence.** The same residual and correction tests as load control.
- **Step control.** A step with no real root, or no convergence, is retried with half the radius. After a converged step the radius doubles back towards `arc_length_radius`.

The tangent is indefinite past a limit point, so arc length uses a direct sparse LU whatever `[Solver]` says. A seeded start (`imperfection_*`) is first brought to equilibrium at λ = 0, as load control's first Newton solve does. A displacement seed therefore does not survive as an imperfection under either method: give an imperfect geometry in `grid.txt` instead.

Reference: M. A. Crisfield, *Non-linear Finite Element Analysis of Solids and Structures*, vol. 1, Wiley 1991, §9.3.

## Primary outputs

- `diagnostics/nonlinear_buckling_diagnostic.log`
- `diagnostics/nonlinear_buckling_summary.json`: increments, last load factor and, for arc length, the radius, ψ, the number of cuts and `stop_reason` (`load_factor_reached`, `num_increments` or `step_failed`)
- `primary_results/nonlinear_buckling_results/continuation_history.csv`
- `primary_results/nonlinear_buckling_results/continuation_displacements.csv`: the full displacement vector at the start and at every converged step

When imperfection seeding is enabled, the summary JSON records the mode index and scale used to perturb the initial displacement field from the linear buckling mode-shape export under the job's results, [`primary_results/modal_results/`](../../src/onedfem/simulation_runner/spectral/vibration_buckling_backend.py).

## CSV schema

`continuation_history.csv` has one row per step, including a failed last one:

- `increment_index`
- `load_factor`: the load factor reached (for arc length, the traced one)
- `converged`
- `iterations_used`
- `residual_norm`
- `tip_dof`, `tip_displacement`: the first DOF of the last node
- `continuation_method`
- `predictor_load_factor`

`continuation_displacements.csv` has `increment_index`, `load_factor` and `U_0` … `U_{n-1}` in global DOF order (six per node).

## Scope note

This workflow traces nonlinear equilibrium of supported beam meshes. It does **not** close the thin-walled lateral–torsional buckling modelling gap documented in [`MODAL_BUCKLING_LTB_VALIDATION.md`](../v/V10_lateral_torsional_buckling.md).
