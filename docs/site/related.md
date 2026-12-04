# Related repositories

1d-fem answers *what does the beam do?* along the span. The cross-section, the laminate and
the geometry come from separate packages with their own documentation; these pages do not
document them.

| Repository | Owns | Relation to 1d-fem |
|---|---|---|
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | One cross-section's stiffness, mass and stress recovery: thin-walled, 2D, GBT and 6 x 6 tables, ply failure, layup derivatives | The **section provider**, a core dependency, loaded at run time through `onedfem.sections` |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | Materials, plies, laminates, ABD, failure criteria | Used through anisotropic-section-model |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | Blade and section geometry (airfoils, lofts, `section_at(z)`) | Optional (`onedfem[geometry]`); read duck typed, never imported by `src/onedfem` |
| [shell-fem](https://github.com/samhughes-fea/shell-fem) | Shell and solid models of the blade | Reference results in examples and validation only |

`tests/test_repo_boundaries.py` fails if library code imports any of them. The section
contract between 1d-fem and its provider is `onedfem.sections.SECTION_API`; see
[Section stiffness order](/docs/conventions/SECTION_STIFFNESS_ORDER.md) for the frames.
