# D10 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found, completed when it is fixed, and never
deleted. GitHub Issues stays the live tracker ([D12](D12_tracker.md)). An intended
design change, such as a breaking section-contract release, is not a bug.

| ID | Area | Summary | Status | Issue |
|---|---|---|---|---|
| [PK-001](#pk-001) | packaging | The `sections` and `geometry` extras pin sibling packages by tag, so they conflict with a consumer's commit lock | Open | [#106](https://github.com/samhughes-fea/1d-fem/issues/106) |

Areas: `EL` elements, `SC` sections, `SV` solvers, `PP` post-processing, `JI` job
input, `EX` examples, `PK` packaging and releases.

Defects found and fixed before this log was started (the Timoshenko and Levinson shear
forces, the tip-deflection investigation, the shape-function fix) are described in the
investigation reports kept under `docs/d/internal/reports/` and in the
[changelog](../../CHANGELOG.md).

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
