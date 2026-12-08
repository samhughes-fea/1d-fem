# D1 · Architecture

```{include} ../../ARCHITECTURE.md
:start-line: 8
:relative-docs: docs/
:relative-images:
```

## Diagrams

The diagrams below draw the finite element pipeline stage by stage.

| Diagram | File | Description |
|--------|------|-------------|
| Pipeline overview | [pipeline_overview.md](D1_architecture/pipeline_overview.md) | End-to-end flow from job discovery to results and post-processing.
| Static simulation flow | [static_simulation_flow.md](D1_architecture/static_simulation_flow.md) | Stage-by-stage linear-static workflow (prepare → assemble → BCs → condense → solve → reconstruct → primary/secondary/tertiary results). Filename is historical (linear-static only; there is no `static_simulation` Python module).
| Data flow | [data_flow.md](D1_architecture/data_flow.md) | Job input files and result output directories/artifacts.
| Component structure | [component_structure.md](D1_architecture/component_structure.md) | Top-level modules (pre_processing, processing, simulation_runner, post_processing) and dependencies.

Diagrams use [Mermaid](https://mermaid.js.org/) and render in GitHub and most Markdown viewers.

```{toctree}
:hidden:

D1_architecture/pipeline_overview
D1_architecture/static_simulation_flow
D1_architecture/data_flow
D1_architecture/component_structure
```
