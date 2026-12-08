# Architecture

How 1d-fem is put together: how a job directory becomes beam results, what each
package does, the layers its imports follow and where it plugs into the rest of the
suite. Scope (what belongs here at all) is in
[SCOPE.md](https://github.com/samhughes-fea/1d-fem/blob/main/SCOPE.md); the reasons
behind the big choices are in [docs/decisions/](docs/decisions/README.md); the stage
by stage diagrams are in [D1](docs/d/D1_architecture.md#diagrams).

## Data flow

```mermaid
flowchart LR
    J[job directory<br/>element, grid, material, section, settings, loads] --> P[parsing]
    SP[section provider<br/>anisotropic-section-model by default] --> E
    P --> E[element_library<br/>ElementFactory: K_e, F_e]
    E --> R[simulation_runner<br/>static, eigen, buckling, harmonic, transient]
    R --> S[processing<br/>assemble, constrain, solve, recover]
    S --> O[results directory<br/>primary, secondary, tertiary]
    O --> V[post_processing<br/>figures, limit states, sensitivities]
```

1. **Jobs.** `onedfem-run-jobs` (`workflow_orchestrator.run_job.main`) finds the jobs
   under `jobs/`, makes a results directory for each and runs `process_job`, in
   parallel where it can.
2. **Parse.** `pre_processing.parsing` reads the job's input files (elements, grid,
   materials, sections, settings, loads, prescribed displacements) into arrays and
   dictionaries.
3. **Elements.** `pre_processing.element_library.ElementFactory` builds the elements
   named in the job (bar and truss; Euler-Bernoulli, Timoshenko, Levinson, Reddy,
   Benscoter and GBT beams; linear, corotational, total and updated Lagrangian) and
   computes their `K_e` and `F_e`. Sections come from the section
   provider (`onedfem.sections`).
4. **Solve.** `process_job` picks the runner for `simulation_settings.type`. The
   runner chains the `processing` steps for its analysis: prepare, assemble, apply
   supports, condense, solve, reconstruct.
5. **Results.** The runner writes primary (displacements), secondary (strains,
   section forces) and tertiary (integrated) results to the job's results directory;
   `post_processing` reads them for figures, limit states and sensitivities.

## Packages

| Package | Role | Depends on |
|---------|------|------------|
| `stage_log`, `paths` | Stage timing on one shared logger; repository paths. | — |
| `sections` | The section provider seam: loads the provider package on first use and converts its sections to the beam axes. | — (the provider is imported by name at run time) |
| `pre_processing` | Parsing, the element library, meshes, loads, containers, section integration and `section_job`. | `sections` |
| `post_processing` | Stations, limit states, failure, sensitivities, graphical output. | `pre_processing`, `sections`, `stage_log` |
| `processing` | Assembly, supports, solvers and result recovery per analysis: `static`, `eigen`, `buckling`, `harmonic`, `spectral`, `transient`, `boundary_supports`, `common`. | `pre_processing`, `post_processing`, `stage_log` |
| `simulation_runner` | One runner per analysis (`LinearStaticSimulationRunner`, `NonlinearStaticSimulationRunner`, `EigenSimulationRunner`, `LinearBucklingSimulationRunner`, `NonlinearBucklingSimulationRunner`, `HarmonicSimulationRunner`, `TransientSimulationRunner`). | `processing` and below |
| `workflow_orchestrator` | Job discovery, `process_job`, run manifests and log review. | everything above |
| `interfaces.blade` | Adapters from blade geometry (duck typed) to beam jobs and sections. | `pre_processing`, `sections` |

## Layering rules

- Imports point down the table above, from `workflow_orchestrator` at the top to
  `stage_log`, `paths` and `sections` at the bottom. `processing` uses
  `post_processing` only for its station and limit-state helpers, which sit below the
  solvers; `post_processing` never imports a solver or a runner. The layers are
  `paths`, `sections`, `stage_log` (0) < `pre_processing` (1) < `post_processing` (2) <
  `processing` (3) < `simulation_runner` (4) < `workflow_orchestrator`, `interfaces` (5),
  and `tests/test_import_boundary.py` checks them, including imports inside functions.
- `interfaces` sits at the edge: core packages never import it. Three old module paths
  in `pre_processing` (`mesh_library.blade_beam_job` and the two
  `section_integration.*.from_geometry`) are aliases that hand back the moved `interfaces.blade` modules.
- `src/onedfem` imports no other repository of the suite. Sections come through the
  provider seam in `onedfem.sections`, which anisotropic-section-model fills by
  default and another package with the same modules can replace; blade geometry is
  read by duck typing. `tests/test_repo_boundaries.py` checks both rules.

## Where to look

| To change | Start in |
|-----------|----------|
| Job discovery and the per-job pipeline | `workflow_orchestrator/run_job.py` |
| Reading a job file | `pre_processing/parsing/` |
| An element's `K_e` and `F_e` | `pre_processing/element_library/` |
| Section provider and axes | `sections.py` |
| Linear statics end to end | `simulation_runner/static/linear_static_simulation.py` |
| Eigen and buckling | `simulation_runner/eigen/`, `simulation_runner/buckling/`, `simulation_runner/spectral/` |
| Results written per job | `processing/static/results/` |
| Blade beam jobs | `interfaces/blade/` |
