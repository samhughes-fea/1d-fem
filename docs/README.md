# docs

The Markdown of the [documentation site](https://samhughes-fea.github.io/1d-fem/), as
four manuals after the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md).

| Path | Holds |
|---|---|
| [index.md](index.md) | The site's landing page |
| [u/](u/index.md) | U, use: examples, job file formats, analysis settings, axes and DOF order; `u/api/` is generated at build time |
| [r/](r/index.md) | R, reference: element, section and design-feature formulations; `r/proofs/` holds the short proofs they cite |
| [v/](v/index.md) | V, validation: reference contracts and benchmarks, and the list of validation and verification cases |
| [d/](d/index.md) | D, development: architecture, standards, releases, this site, roadmap, bug and feature logs, tracker |
| `d/internal/` | Plans, reviews and investigation reports, kept for their history and not built |
| [decisions/](decisions/0001-precurvature-on-frame-types-only.md) | Decision records |
| [CHANGELOG.md](../CHANGELOG.md) | Changes by release |
| [conf.py](conf.py), `_static/`, `_extra/`, [nitpick-baseline.txt](nitpick-baseline.txt) | The Sphinx build ([D6](d/D6_docs_site.md)) |

The example READMEs (`examples/`) and the case READMEs (`validation/`, `verification/`)
stay next to their scripts and figures; the U and V manuals list them.
