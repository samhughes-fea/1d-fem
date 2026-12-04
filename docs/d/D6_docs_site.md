# D6 · Building this site

The site is built with [Sphinx](https://www.sphinx-doc.org) and
[MyST](https://myst-parser.readthedocs.io) and follows the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md):
four manuals, U use (`docs/u/`), R reference theory (`docs/r/`), V validation
(`docs/v/`) and D development (`docs/d/`), each with an index of documents keyed U1, R1,
V1, D1.

```bash
pip install -r requirements/docs.txt -r requirements/sections.txt && pip install -e .
sphinx-build -W -n -c docs . docs/_build/html
```

and open `docs/_build/html/index.html`. The source directory is the repository root so
that the example READMEs and the case READMEs under `validation/` and `verification/`
stay next to their scripts and figures and read the same on GitHub; `docs/conf.py`
lists the pages that go in (`include_patterns`). To add a manual page, give it the next
key of its manual, name the file `<key>_<topic>.md` and add it to the manual's index
table and table of contents (the build fails on a page that is in none).

- **Checks.** CI builds with warnings as errors (`-W`) and every cross-reference
  resolved (`-n`), runs the doctests (`-b doctest`), reports docstring coverage with
  `interrogate`, and checks external links weekly (`-b linkcheck`).
- **API reference.** `docs/u/api/` is written at build time from the module selection
  in `scripts/build_api_reference.py` (modules that declare `__all__` or a `Public API`
  section), with the full docstrings through autodoc. It is not committed.
- **Tracker.** `scripts/tracker.py` rewrites [D12](D12_tracker.md) from GitHub Issues
  before each published build.
- **Math.** Pages keep GitHub's `\( \)` and `\[ \]`; the build turns them into MyST's
  `$ $` and `$$ $$`.
- **Links.** A relative link to a file that is not a page of the site (source code, data,
  a job directory) is pointed at the file on GitHub.
- **Internal documents.** Plans, reviews and investigation reports live under
  `docs/d/internal/`, start with an **Audience: internal** banner and are not built.
- **Publishing.** `.github/workflows/docs.yml` builds the site on every pull request and
  publishes it to GitHub Pages from `main`.
