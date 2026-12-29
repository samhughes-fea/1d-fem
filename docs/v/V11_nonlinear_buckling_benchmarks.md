# V11 · Nonlinear buckling benchmarks and validation status

This note records the current nonlinear buckling validation posture for the continuation workflow implemented by [`NonlinearBucklingSimulationRunner`](../../src/onedfem/simulation_runner/buckling/nonlinear_buckling_simulation.py).

## Scope

The current implementation supports:

- load-control continuation
- arc-length continuation through limit points (Crisfield, bordered corrector; [U13](../u/U13_nonlinear_buckling.md#arc-length))
- imperfection seeding from linear buckling mode shapes (brought to equilibrium before the path starts, so a geometric imperfection belongs in `grid.txt`)

It does **not** claim branch switching at bifurcation points.

## In-repository benchmark ladder

| Level | Coverage | Status | Reference |
|---|---|---|---|
| Dispatch | [`tests/test_nonlinear_buckling_dispatch_mvp.py`](../../tests/test_nonlinear_buckling_dispatch_mvp.py) | Implemented | runner wiring and artifact generation |
| Continuation smoke | [`tests/test_nonlinear_buckling_continuation_smoke.py`](../../tests/test_nonlinear_buckling_continuation_smoke.py) | Implemented | history CSV, imperfection seeding, arc length to the full load |
| Job input | [`tests/test_nonlinear_buckling_job_input.py`](../../tests/test_nonlinear_buckling_job_input.py) | Implemented | the job's supports and `[Buckling]` keys reach the runner; the load-control path accumulates (SV-003) |
| Arc length | [`tests/test_arc_length.py`](../../tests/test_arc_length.py) | Implemented | a cubic with two limit points traced exactly (cylindrical and spherical); Williams' toggle frame past its limit load (33.8 lb within 3 %); a deep arch past its limit load, against DaDeppo and Schmidt (1975) and the rod's own equations |
| Imperfect column continuation | [`jobs/job_benchmark_nl_buckling_imperfect_column/`](../../jobs/job_benchmark_nl_buckling_imperfect_column/), [`NONLINEAR_BUCKLING_IMPERFECT_COLUMN_BENCHMARK.md`](V12_imperfect_column.md) | Implemented (acceptance level) | pinned job + repository acceptance criteria; not yet literature-calibrated |
| Published post-buckling benchmark | not yet added | Pending | future pinned `jobs/job_*` reference case |

## Recommended benchmark progression

### 1. Imperfect Euler column

Use a straight prismatic column with:

- pinned or cantilever boundary conditions fixed in the job docstring
- axial compression
- imperfection seeded from the first linear buckling mode

Acceptance for the current phase:

- run completes
- continuation history is written
- imperfection metadata is present in [`nonlinear_buckling_summary.json`](../../src/onedfem/simulation_runner/buckling/nonlinear_buckling_simulation.py)
- displacement path is non-trivial and reproducible

### 2. Arc-length benchmark

`tests/test_arc_length.py` traces Williams' toggle frame (two clamped members, span 2 × 12.943 in, rise 0.386 in) through its limit point with corotational elements. Worked example 22 (snap-through) compares a full path with an independent reference.

It also takes the clamped-hinged arch of 215 degrees under a crown load past its limit point (radius 100, `EI` 1e6, `EA` 2.29e6). The rod's equations, solved independently, give a limit load of 8.967 `EI/R²` against the 8.97 of DaDeppo and Schmidt (1975, *Instability of clamped-hinged circular arches subjected to a point load*, J. Appl. Mech. 42, 894; published study, within 0.1 %). The job's path on 80 straight elements stays within 2.5 % of the rod's limit load along the path (equations): 1 % at the limit, 1.9 % one step past it, from the locking of [EL-013](../d/D10_bug_log.md#el-013). 120 elements give 0.2 % at the limit.

### 3. Literature-calibrated post-buckling case

Only add a tolerance-bound benchmark when these are pinned:

- geometry
- material
- end conditions
- load definition
- response scalar used for comparison

## Repository policy

- Keep nonlinear buckling benchmark claims narrower than linear buckling claims.
- Carry forward the thin-walled lateral–torsional buckling caveat from [`MODAL_BUCKLING_LTB_VALIDATION.md`](V10_lateral_torsional_buckling.md).
- Prefer pinned jobs and explicit response scalars over qualitative screenshots.

## Current recommended CI set

- [`tests/test_nonlinear_buckling_dispatch_mvp.py`](../../tests/test_nonlinear_buckling_dispatch_mvp.py)
- [`tests/test_nonlinear_buckling_continuation_smoke.py`](../../tests/test_nonlinear_buckling_continuation_smoke.py)

These are smoke/regression checks, not final scientific validation closure.
