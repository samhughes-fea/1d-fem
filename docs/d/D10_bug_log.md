# D10 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found, completed when it is fixed, and never
deleted. GitHub Issues stays the live tracker ([D12](D12_tracker.md)). An intended
design change, such as a breaking section-contract release, is not a bug.

| ID | Area | Summary | Status | Issue |
|---|---|---|---|---|
| [PK-001](#pk-001) | packaging | The `sections` and `geometry` extras pin sibling packages by tag, so they conflict with a consumer's commit lock | Open | [#106](https://github.com/samhughes-fea/1d-fem/issues/106) |
| [SV-001](#sv-001) | solvers | The runtime telemetry slept 0.2 s per snapshot, about 2.4 s per Newton iteration | Fixed | [#175](https://github.com/samhughes-fea/1d-fem/issues/175) |
| [SV-003](#sv-003) | solvers | Nonlinear buckling jobs ran clamped at their first node, dropped their `[Buckling]` continuation keys and restarted every increment from zero | Fixed | [#195](https://github.com/samhughes-fea/1d-fem/issues/195) |
| [EX-001](#ex-001) | examples | `ply_failure`'s first-ply-failure factors no longer match its README | Open | [#168](https://github.com/samhughes-fea/1d-fem/issues/168) |
| [EX-002](#ex-002) | examples | The blade examples looked for the IEA 15 MW data at a path the blade database does not use | Fixed | [#167](https://github.com/samhughes-fea/1d-fem/issues/167) |
| [EX-003](#ex-003) | examples | `blade_section_2d` stopped with an `AttributeError` on laminate-constitutive-model 0.7.0's `MaterialCard` | Fixed | [#167](https://github.com/samhughes-fea/1d-fem/issues/167) |

Areas: `EL` elements, `SC` sections, `SV` solvers, `PP` post-processing, `JI` job
input, `EX` examples, `PK` packaging and releases.

Defects found and fixed before this log was started (the Timoshenko and Levinson shear
forces, the tip-deflection investigation, the shape-function fix) are described in the
investigation reports kept under `docs/d/internal/reports/` and in the
[changelog](../../CHANGELOG.md).

## Solvers (SV)

### SV-001

**Status:** Fixed, found 2026-12-09.

**Symptom.** Nonlinear static jobs spent most of their wall time asleep: every Newton
iteration took about 2.4 s more than its arithmetic, whatever the model size.
`examples/large_rotation/08_follower_loads` took 21 min for 1 min 20 s of CPU.

**Evidence.** `py-spy` on the running example showed the main thread idle in
`psutil.cpu_percent` under `RuntimeMonitorTelemetry._current_usage`, which asked for a
0.2 s measuring interval (`CPU_INTERVAL = 0.2`). Each `with monitor.stage(...)` takes two
snapshots, and the nonlinear static runner opens six stages per Newton iteration. Issue
[#175](https://github.com/samhughes-fea/1d-fem/issues/175).

**Fix.** `CPU_INTERVAL = None`: `cpu_percent` returns the use since the previous call
without sleeping (the constructor already primes it). `tests/test_runtime_telemetry.py`
fails when a snapshot takes 50 ms or more. Example 08 now takes 2 min (was 21 min) and example 07 33 s (was 405 s), with the same
results.

### SV-003

**Status:** Fixed, found 2026-12-10.

**Symptom.** A nonlinear buckling job (`[Buckling] nonlinear_buckling = true`) did not
run the model in its files. It was clamped at its first node whatever its supports said;
`num_increments`, `load_factors`, `continuation_method`, `arc_length_*`,
`imperfection_*` and `line_search*` (all in U13) were dropped without a warning; and
under load control every increment started again from zero displacement, so
`continuation_history.csv` showed a tip displacement of zero at every load.

**Evidence.** `NonlinearBucklingSimulationRunner` never gave its static runner the job's
`prescribed_displacement.txt`, and `ModifyGlobalSystem` clamps DOFs 0 to 5 when it has
none. The `[Buckling]` parser kept only six keys. The load-control step returned no
displacement, so the runner kept the one it started with. `jobs/job_smoke_buckling` with
`num_increments = 2` reported `increments_requested: 1`. Found building worked example
22. Issue [#195](https://github.com/samhughes-fea/1d-fem/issues/195).

**Fix.** The runner passes the job's prescribed displacements, the parser keeps the U13
keys (they win over the `[Nonlinear]` defaults), and the load-control step returns its
displacement. `tests/test_nonlinear_buckling_job_input.py` checks a column clamped at its
last node, the parsed keys, and that the path accumulates. The imperfect-column smoke
test put its mode-shape file in the job folder instead of the results; it only passed
because `imperfection_*` was dropped.

## Packaging (PK)

### PK-001

**Status:** Open, found 2026-12-03.

**Symptom.** A consumer that locks anisotropic-section-model, laminate-constitutive-model
or implicit-geometry-kernel by commit cannot install `onedfem[sections]` or
`onedfem[geometry]` beside them: pip refuses two different direct URLs for one package.

**Evidence.** The extras in `pyproject.toml` name the siblings by tag
(`@v0.12.0`, `@v0.5.0`, `@v0.9.7`); installing a commit-pinned
anisotropic-section-model with `onedfem[sections]` from `main` fails with
"Cannot install ... because these package versions have conflicting dependencies".
Installs without the extras are not affected. Issue
[#106](https://github.com/samhughes-fea/1d-fem/issues/106).

## Examples (EX)

### EX-001

**Status:** Open, found 2026-12-09.

**Symptom.** `examples/thin_walled/03_ply_failure` gives first-ply-failure factors 4 to 13 %
above the ones its README states; the README's "Tsai-Wu differs by 10 %" is now 22 %.

**Evidence.** Re-run on main at dbb3015 (ASM 0.18.0, LCM 0.7.0): Tsai-Wu 5.37 (README 4.75),
Hashin 6.17 (5.69), Puck 5.77 (5.33) on thin walls, and 4.41 (4.26), 6.17 (5.59), 5.72 (5.24)
on 2D sections. The parent of #166 with the old pins gives the same numbers, so a change
between 3 November and #166 moved them. Issue
[#168](https://github.com/samhughes-fea/1d-fem/issues/168).

### EX-002

**Status:** Fixed, found 2026-12-09.

**Symptom.** With the blade database cloned to `private_data/`, the blade example, the IEA 15 MW
section validation and their tests still skipped as if the data were missing.

**Evidence.** `examples/iea15mw/private_data.py` read the hard-coded path
`iea15/derived/sections/precomp/precomp_sections.json`; the database's `catalogue.yaml` keeps
blade `iea15` under `wind/iea15/`.

**Fix.** `examples/_shared/private_data.py` looks a blade up by its catalogue key
(`catalogue_input("iea15", "precomp_sections")`), so the path comes from the catalogue.
Verified by running the blade example against a checkout laid out as the catalogue says.
Issue [#167](https://github.com/samhughes-fea/1d-fem/issues/167).

### EX-003

**Status:** Fixed, found 2026-12-09.

**Symptom.** `examples/blade/11_blade_section_2d/run.py` stopped in `cap_check` with
`AttributeError: 'MaterialCard' object has no attribute 'E1'`.

**Evidence.** laminate-constitutive-model 0.7.0 (pinned by #166) keeps a card's elastic
constants on `MaterialCard.elastic`. The example went unrun because of
[EX-002](#ex-002), and its test skips without the blade database.

**Fix.** The cap check reads `material.elastic.E1`, as `examples/_shared/thin_walled_jobs.py`
does. Verified by running the example against the blade database: it completes, and
`tests/test_blade_examples.py`'s cap check holds (−4.0 %, inside −8 % to −2 %). Its numbers
have drifted from the committed ones (cap stress difference −4.0 % against −5.2 %); that is
left to [#168](https://github.com/samhughes-fea/1d-fem/issues/168) with the other stale
examples.
