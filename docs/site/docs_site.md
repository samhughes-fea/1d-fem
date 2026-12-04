# Building this site

The site is built with [Sphinx](https://www.sphinx-doc.org) and
[MyST](https://myst-parser.readthedocs.io), so the Markdown pages under `docs/`, the example
READMEs and the validation pages are used where they are and read the same on GitHub.

```bash
pip install -r requirements/docs.txt -r requirements/sections.txt && pip install -e .
sphinx-build -c docs/site . docs/site/_build/html
```

and open `docs/site/_build/html/index.html`. The source directory is the repository root;
`docs/site/conf.py` lists the pages that go in (`include_patterns`) and the working
documents that stay out. To add a page, add it to a table of contents in `docs/site/` (the
build warns about a page that is in no table of contents).

- **API reference.** `docs/site/api/` is written at build time from the same module
  selection as `scripts/build_api_reference.py` (modules that declare `__all__` or a
  `Public API` section), with the full docstrings through autodoc. It is not committed.
- **Math.** Pages keep GitHub's `\( \)` and `\[ \]`; the build turns them into MyST's
  `$ $` and `$$ $$`.
- **Links.** A relative link to a file that is not a page of the site (source code, data,
  a job directory) is pointed at the file on GitHub.
- **Publishing.** `.github/workflows/docs.yml` builds the site on every pull request and
  publishes it to GitHub Pages from `main`.
