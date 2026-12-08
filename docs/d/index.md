# D · Development

How 1d-fem is built, tested and released, and the records kept while it changes. The
rules for changing the repository are in
[AGENTS.md](https://github.com/samhughes-fea/1d-fem/blob/main/AGENTS.md), on top of the
shared [development standards](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards);
D links to those standards rather than restating them.

| Key | Document |
|---|---|
| [D1](D1_architecture.md) | Architecture: data flow, packages and their layers, the pipeline diagrams |
| [D2](D2_api_standards.md) | API standards — 1D FEM (beams / frames) |
| [D3](D3_formulation_docstrings.md) | Formulation and tensor docstrings (checklist) |
| [D4](D4_testing.md) | Testing standards |
| [D5](D5_releases.md) | Releasing |
| [D6](D6_docs_site.md) | Building this site |
| [D7](D7_weak_form_audit.md) | Weak-form Gauss audit (`src/onedfem/pre_processing/element_library`) |
| [D8](D8_production_readiness.md) | Non-static production-readiness checklist |
| [D9](D9_roadmap.md) | Research tracks (out of band from §4 harmonic releases) |
| [D10](D10_bug_log.md) | Bug log |
| [D11](D11_feature_log.md) | Feature log |
| [D12](D12_tracker.md) | Tracker |

Also here: the [scope](/SCOPE.md), [contributing](/CONTRIBUTING.md), the
[decision records](/docs/decisions/0001-precurvature-on-frame-types-only.md) and the
[changelog](/docs/CHANGELOG.md). Plans, reviews and investigation reports are kept in
the repository under `docs/d/internal/`, outside the site.

```{toctree}
:hidden:
:caption: Architecture and standards

D1_architecture
D2_api_standards
D3_formulation_docstrings
D4_testing
D5_releases
D6_docs_site
D7_weak_form_audit
```

```{toctree}
:hidden:
:caption: Plans and records

D8_production_readiness
D9_roadmap
D10_bug_log
D11_feature_log
D12_tracker
```

```{toctree}
:hidden:
:caption: Scope, decisions and history

/SCOPE
/CONTRIBUTING
/docs/decisions/0001-precurvature-on-frame-types-only
/docs/CHANGELOG
```
