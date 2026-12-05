# U4 · Simulation settings taxonomy (§1–§5)

Job files **`simulation_settings.txt`** map to five canonical analysis families. After [`parse_simulation_settings`](../../src/onedfem/pre_processing/parsing/simulation_settings_parser.py), **`settings["type"]`** is always one of: **`static`**, **`eigen`**, **`transient`**, **`harmonic`**, **`buckling`**. Resolution rules live in [`simulation_settings_resolution.py`](../../src/onedfem/pre_processing/parsing/simulation_settings_resolution.py) (`finalize_simulation_settings`).

## Sections

| Header | Taxonomy | Role |
|--------|----------|------|
| `[Static]` | §1 | Optional `enabled`; static jobs usually rely on `[Type] static` and `[Newton]` / `[Nonlinear]` for nonlinear behaviour. |
| `[Eigen]` | §2 | `enabled`, `num_modes` (vibration eigenproblem). Optional **`dense_threshold`** (int, default **512**): passed to [`SolveGeneralizedEigenproblem`](../../src/onedfem/processing/spectral/operations/solve_generalized_eigenproblem.py) to choose dense vs sparse paths inside [`smallest_generalized_eigenpairs`](../../src/onedfem/processing/eigen/smallest_generalized_eigenpairs.py). Optional **`fixed_node_id`** (int): clamp all global DOFs at that node for penalty BCs when combined with prescribed data (see [`processing.boundary_supports`](../../src/onedfem/processing/boundary_supports/__init__.py)); if `prescribed_displacement_dict` is absent, same anchor semantics as §3 (node clamp or legacy first six DOFs). |
| `[Transient]` | §3 | `enabled`, `time_step`, `end_time`, `scheme`; merges with legacy `[Dynamic]` when present. Authoritative merged dict: **`effective_transient_config`** in [`simulation_settings_resolution.py`](../../src/onedfem/pre_processing/parsing/simulation_settings_resolution.py). Optional BC: **`fixed_node_id`**. Loads: **`load_scale`**, **`load_ramp`**, **`force_time_series_file`** (two columns `time` + scalar scale on `F_ref`, or `time` plus one column per global DOF), **`force_analytic`** (`none` \| `sin` \| `sin_burst`) with **`force_analytic_amplitude`**, **`force_analytic_frequency_hz`**, **`force_analytic_phase_rad`**, **`force_analytic_t_start`**, **`force_analytic_t_end`**. Damping when element `C` is empty: **`rayleigh_alpha`** / **`rayleigh_beta`** (parser aliases **`rayleigh_m`** / **`rayleigh_k`**). Geometric nonlinearity: **`nonlinear = true`** integrates `M a + C v + F_int(u) = F(t)` with the elements' internal force and tangent (HHT-alpha, Newton per step under the **`[Newton]`** tolerances); **`scheme`** = `newmark` (default; trapezoidal when nonlinear) \| `hht` (nonlinear, **`hht_alpha`** in [-1/3, 0], default -0.05). A nonlinear job also takes `follower_load.txt`, scaled by the same time function as the dead loads. See [`nonlinear_time_integration.py`](../../src/onedfem/processing/transient/nonlinear_time_integration.py). |
| `[Harmonic]` | §4 | `enabled` plus frequency sweep / damping keys consumed by [`HarmonicSimulationRunner`](../../src/onedfem/simulation_runner/harmonic/harmonic_simulation.py). Optional **`fixed_node_id`** for penalty BCs (same helper as §2/§3; see **Harmonic keys** below). |
| `[Buckling]` | §5 | `enabled`, `num_modes`, `buckling_prestress`, `buckling_load_factor`, `buckling_nonlinear_prestress_twins`. Optional **`nonlinear_buckling`** (bool, default **false**): when **true**, [`run_job`](../../src/onedfem/workflow_orchestrator/run_job.py) runs [`NonlinearBucklingSimulationRunner`](../../src/onedfem/simulation_runner/buckling/nonlinear_buckling_simulation.py) (MVP stub — not the linearized eigen buckling path); see [`NONLINEAR_BUCKLING_MVP.md`](U14_nonlinear_buckling_runner.md). |
| `[Rotation]` | §1, §2 | Constant rotation of the whole structure, analysed in the rotating frame ([`rotating_frame.py`](../../src/onedfem/pre_processing/element_library/rotating_frame.py)). **`omega`** (rad/s) or **`rpm`**; **`axis`** and **`origin`** (three numbers each, global; default `0, 0, 1` and `0, 0, 0`). Static jobs add the centrifugal load and the spin-softening and rotation-load stiffness. Eigen jobs also add the centrifugal stiffening of the centrifugal state and, with **`gyroscopic`** (default **true**), the Coriolis terms; **`prestress = false`** leaves out the stiffening. **`omega_sweep`** (list of rad/s) writes a Campbell table. Results go to `primary_results/rotation/`: `campbell.csv`, `U_centrifugal.csv`, `f_centrifugal.csv`, complex modes (`modes_real.csv`, `modes_imag.csv`) and `rotating_frame_gauss.csv` (point masses, positions and centrifugal forces at every Gauss point). Straight elements only (rotated and twisted allowed). |
| `[AddedMass]` | §2, §3, §4 | Labelled strip-heave added mass in water ([`added_mass.py`](../../src/onedfem/pre_processing/element_library/added_mass.py)). Off by default (no block, or `model` / `rho_fluid` / `chord` unset): the structural mass is unchanged. **`model = strip_heave`** with **`rho_fluid`** (kg/m³) and **`chord`** (m) adds `M_a` from the Newman/Theodorsen plate formula `m_a' = rho_fluid * pi * (chord/2)**2` on the local heave translation (`heave_local_axis` = `z` or `y`). Optional **`midchord`** (two numbers, m) puts the plate's mid-chord off the beam axis and **`chord_direction`** (two numbers) turns the heave to the plate normal; both are `(X, Y)` section components in the geometry kernel's blade frame B (`X` flapwise towards the suction side, `Y` edgewise towards the trailing edge), read in the element's section axes. A mid-chord point off the axis along the chord couples heave and torsion. From Python, `chord`, `midchord` and `chord_direction` may be given per element (`(n_elem,)`, `(n_elem, 2)`; `added_mass_per_element`). This is a potential-flow model, not a measured frequency in water; seawater density and chord are not filled in. Eigen, transient and harmonic jobs add `M_a` after assembling `M`. Results go to `primary_results/added_mass/`: `added_mass_model.txt` (formula and source) and `added_mass_gauss.csv`. Straight beams only. |

Legacy **`[Modal]`** and **`[Dynamic]`** remain supported; prefer **`[Eigen]`** / **`[Buckling]`** / **`[Transient]`**. Deprecation warnings use **`FEM_SILENCE_LEGACY_SIMULATION_SETTINGS_WARNINGS`** (see [`src/onedfem/simulation_runner/README.md`](../../src/onedfem/simulation_runner/README.md)).

## Legacy type aliases on the `[Type]` line

| Input | Canonical `type` |
|-------|------------------|
| `modal` + default vibration | `eigen` |
| `modal` + `modal.analysis = buckling` | `buckling` |
| `dynamic` | `transient` |
| `static_nonlinear` | `static` + `_resolved_static_kind = nonlinear` |

## Harmonic keys (§4)

Parsed into **`settings["harmonic"]`** and used by **`HarmonicSimulationRunner`** (direct frequency sweep or optional modal superposition). Optional keys (defaults at runtime if omitted): `frequency_min_hz`, `frequency_max_hz`, `num_frequency_points`, `modal_damping_ratio`, `rayleigh_alpha`, `rayleigh_beta`, `load_phase_rad`, `parallel_frequency_sweep`, `mp_damping_reference`, `use_modal_superposition`, `modal_superposition_num_modes`, `prescribed_motion_phase_rad`, `harmonic_linear_solver`, **`fixed_node_id`** (optional int; penalty clamp at that node, consistent with [`resolve_penalty_fixed_dofs`](../../src/onedfem/processing/boundary_supports/__init__.py)). **`[PostProcessing]`** may set **`run_secondary_tertiary_harmonic`**, **`harmonic_frequency_index`**, **`harmonic_secondary_tertiary_all_frequencies`**, **`harmonic_secondary_tertiary_frequency_indices`**, and **`harmonic_secondary_tertiary_displacement_component`** (`real` \| `imag` \| `both`) for formulation-cache stress/strain snapshots from harmonic displacement columns.

Eigen vibration secondary output includes **`{job_name}_modal_generalized_mass.txt`**, per-element modal strain energy **`{job_name}_modal_element_strain_energy.csv`**, and, when element nodal loads are available, **`{job_name}_modal_load_participation.txt`** (absolute mass-normalized projection of the assembled reference load onto each mode).

See [`src/onedfem/simulation_runner/harmonic/README.md`](../../src/onedfem/simulation_runner/harmonic/README.md) and [`HARMONIC_FREQUENCY_DOMAIN.md`](U12_harmonic_analysis.md).

## Processing packages (§2 assembly)

Canonical global **K** / **M** assembly and penalty boundary conditions for eigen, linear buckling prestress-style matrices, and harmonic analysis live under **`processing.eigen`** (`assembly`, `boundary_conditions`). Legacy **`onedfem.processing.modal.*`** submodule shims have been removed; import from **`processing.eigen`** (see [**CHANGELOG.md**](../../CHANGELOG.md) **Removed**).

## Legacy `[Type] modal` / `[Modal]` parsing timeline

The parser still accepts legacy **`[Modal]`** blocks and **`[Type] modal`** (normalized to **`eigen`** / **`buckling`**) and emits **warnings** by default (`FEM_SILENCE_LEGACY_SIMULATION_SETTINGS_WARNINGS=1` silences them). **Removal of this compatibility path is not scheduled before v0.5.0.** When a removal release is planned, [**CHANGELOG.md**](../../CHANGELOG.md) and this document will record the migration expectation (canonical **`[Eigen]`** / **`[Buckling]`** and **`[Type]`** lines) and any change to the silence flag.

Set **`FEM_LEGACY_MODAL_ERROR=1`** (**`true`** / **`yes`** / **`on`**) to **raise** `ValueError` on legacy **`[Modal]`** or **`[Type] modal`** input (CI stricter than warnings-only).

**Policy summary:** legacy job text stays supported until at least **v0.5.0**; strict env rejects it in CI; **`simulation_runner.modal`** import shims are already **gone** (use **`simulation_runner.spectral`**).

## Terminology: “modal” in docs vs packages

- **Job-file legacy “modal”:** **`[Type] modal`** and **`[Modal]`** sections — deprecated; canonical **`eigen`** / **`buckling`** + **`[Eigen]`** / **`[Buckling]`**.
- **`processing.modal`:** placeholder package only — no **`onedfem.processing.modal.assembly`** etc.; use **`processing.eigen`** and **`processing.buckling`**.
- **`src/onedfem/simulation_runner/spectral/`:** shared **`VibrationBucklingBackend`** for **`EigenSimulationRunner`** / **`LinearBucklingSimulationRunner`** — not the removed **`ModalSimulationRunner`** façade. The **`simulation_runner.modal`** Python shim is **removed**; import from **`simulation_runner.spectral`** ([CHANGELOG](../../CHANGELOG.md)).
- **Results keys / folders named “modal”:** e.g. **`run_secondary_tertiary_modal`**, **`primary_results/modal_results/`** — legacy **naming** retained for **on-disk stability** (eigen/buckling primary `.txt`, harmonic **`harmonic_modal_basis_dir`**, manifests). Prefer **`run_secondary_tertiary_eigen`** / **`run_secondary_tertiary_buckling`** in new job prose ([**`RESULTS_DESIGN.md`**](../../src/onedfem/processing/static/results/RESULTS_DESIGN.md)). Renaming the results folder would be a **semver-major** migration (not done here).

## Deferred / follow-up (not parsed today)

These are **not** read from `simulation_settings.txt` yet; reserved for future product work:

| Topic | Intent |
|-------|--------|
| **`[Eigen] participation_load_scale`** | Optional scalar to scale assembled nodal `F` used only for **`modal_load_participation.txt`** without editing load files. |
| **Transient Rayleigh vs element `C`** | When **both** assembled element damping **`C`** (non-empty) and **`rayleigh_alpha` / `rayleigh_beta`** are set, **`TransientSimulationRunner`** keeps **element `C`** and **ignores** Rayleigh for assembly (warning in logs). Combining models would need an explicit policy and tests. |
