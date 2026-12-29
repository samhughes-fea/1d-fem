"""Sphinx configuration for the 1d-fem documentation site.

Build from the repository root::

    pip install -r requirements/docs.txt && pip install -e .
    sphinx-build -W -n -c docs . docs/_build/html

The site is four manuals after the shared documentation standard: U use (``docs/u``),
R reference theory (``docs/r``), V validation (``docs/v``) and D development
(``docs/d``), and the worked examples (``docs/examples``). The source directory is the
repository root, so the example READMEs and the case READMEs under ``validation/`` and
``verification/`` are used where they are, next to their scripts and figures, and read
the same on GitHub; the worked-examples part and the V manual list them. Only the files
matched by ``include_patterns`` are read. The API reference is generated at build time
into ``docs/u/api/`` (not committed) from the module selection
in ``scripts/build_api_reference.py``.
"""

from __future__ import annotations

import importlib
import inspect
import os
import posixpath
import re
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(REPO, "src"))
sys.path.insert(0, os.path.join(REPO, "scripts"))

import onedfem  # noqa: E402

GITHUB = "https://github.com/samhughes-fea/1d-fem"

project = "1d-fem"
author = "Sam Hughes"
copyright = "2026, Sam Hughes"
release = onedfem.__version__
version = release

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.linkcode",
    "sphinx.ext.doctest",
    "sphinxcontrib.mermaid",
    "sphinx_design",
]

root_doc = "docs/index"
source_suffix = {".md": "markdown", ".rst": "restructuredtext"}

# The pages of the site. Everything else in the repository is left out.
include_patterns = [
    "docs/index.md",
    "docs/u/**",
    "docs/r/**",
    "docs/v/**",
    "docs/d/**",
    "docs/examples/**",
    "docs/decisions/*.md",
    "CHANGELOG.md",
    "README.md",
    "SCOPE.md",
    "CONTRIBUTING.md",
    "examples/README.md",
    "examples/**/README.md",
    "validation/README.md",
    "validation/README_VALIDATION_ABAQUS.md",
    "validation/*/README*.md",
    "validation/gbt_2d_box/study/README.md",
    "validation/abaqus/shell_validation/*.md",
    "verification/README_ROARK_VERIFICATION.md",
    "verification/roark/*.md",
    "verification/blade_section_prism/README.md",
]
# Internal working documents (plans, reviews, investigation reports) stay in the
# repository under docs/d/internal/ but are not pages of the site.
exclude_patterns = [
    "docs/_build/**",
    "docs/d/internal/**",
    "**/results/**",
    "**/output/**",
]

myst_enable_extensions = ["dollarmath", "amsmath", "colon_fence", "deflist"]
myst_heading_anchors = 4  # GitHub-style anchors, so links like file.md#a-section resolve
myst_fence_as_directive = ["mermaid"]
mermaid_d3_zoom = False

autodoc_default_options = {"member-order": "bysource"}
autodoc_typehints = "signature"
autodoc_mock_imports = ["implicit_geometry_kernel"]
napoleon_google_docstring = True
napoleon_numpy_docstring = True
napoleon_use_ivar = True  # Attributes as fields, so an attribute is not described twice
napoleon_custom_sections = ["Public API"]  # a rubric, not a section heading repeated per module

html_theme = "furo"
html_title = f"1d-fem {release}"
html_static_path = ["_static"]
html_extra_path = ["_extra"]
html_theme_options = {
    "source_repository": GITHUB + "/",
    "source_branch": "main",
    "source_directory": "",
    "footer_icons": [],
}

# Every cross-reference must resolve (-n), except to the standard library, NumPy, SciPy
# and the sibling packages: the build stays offline, so it has no intersphinx inventories
# to resolve them with. What is left over from before -n was turned on is listed in
# docs/nitpick-baseline.txt; that list only shrinks.
nitpicky = True
nitpick_ignore_regex = [
    (r"py:(class|obj|func|meth|attr|mod|exc|data)",
     r"(numpy|np|scipy|typing|abc|enum|collections|pathlib|types|logging|os|io|re|json|"
     r"dataclasses|functools|itertools|concurrent|multiprocessing|matplotlib|"
     r"anisotropic_section_model|laminate_constitutive_model|implicit_geometry_kernel)(\..*)?"),
    (r"py:class", r"ndarray|array|array_like|ArrayLike|NDArray|csr_matrix|spmatrix|Path|"
     r"sequence|mapping|iterable|callable|dict|list|tuple|set|str|int|float|bool|None|"
     r"optional|default.*|shape.*|.* of .*|.* to .*|\{.*|.*\}|'.*'|\(.*|.*\)|[0-9.]+|"
     r"[a-zA-Z_]\w*\s.*"),
]
with open(os.path.join(HERE, "nitpick-baseline.txt"), encoding="utf-8") as _baseline:
    nitpick_ignore = [
        tuple(line.split("\t", 1))
        for line in _baseline.read().splitlines()
        if line and not line.startswith("#")
    ]
napoleon_preprocess_types = True

linkcheck_ignore = [
    r"https://github\.com/samhughes-fea/[^/]+/(blob|tree)/main/.*#L\d+.*",  # line anchors are rendered by JavaScript
]
linkcheck_anchors_ignore_for_url = [r"https://github\.com/.*"]
linkcheck_timeout = 30
linkcheck_retries = 2

suppress_warnings = ["myst.header"]  # pages that start below level 1 or skip a level


# --- API reference -------------------------------------------------------------------

API_DIR = os.path.join(HERE, "u", "api")


def _write_api_pages() -> None:
    """Write one autodoc page per group of ``scripts/build_api_reference.PAGES``."""
    import build_api_reference as api

    os.makedirs(API_DIR, exist_ok=True)
    index = [
        "# API reference",
        "",
        ("Generated from the docstrings of the modules that declare `__all__` or a `Public API` "
         "section. The theory behind each part is in the [R manual](../../r/index.md) and the job "
         "file formats in the [U manual](../index.md)."),
        "",
        "```{toctree}",
        ":maxdepth: 1",
        "",
    ]
    pages = {page: (title, [m for root in roots for m in api._modules(root.lstrip("+"))
                            if api._declares_api(api._path(m))], intro)
             for page, (title, roots, intro) in api.PAGES.items()}
    documented = {m for _, mods, _ in pages.values() for m in mods}
    emitted_modules: set = set()
    emitted_objects: set = set()  # an object re-exported by several packages is listed once
    for page, (title, mods, intro) in pages.items():
        stem = page[:-3]
        index.append(stem)
        lines = [f"# {title}", "", intro, ""]
        if page == "elements.md":
            lines += ["## Element types", "", "The `element_type` names a job's `element.txt` accepts.", "",
                      api._element_table(), "## Modules", ""]
        for mod_name in mods:
            if mod_name in emitted_modules:
                continue
            emitted_modules.add(mod_name)
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    mod = importlib.import_module(mod_name)
            except Exception as e:  # noqa: BLE001 - optional dependencies
                first = str(e).splitlines()[0][:120] if str(e) else ""
                lines += [f"## `{mod_name}`", "", f"Not imported here ({type(e).__name__}: {first}).", ""]
                continue
            # a package that re-exports names documented in their own module lists them once,
            # there, instead of twice
            names = [n for n in api._public_names(mod)
                     if getattr(getattr(mod, n), "__module__", mod_name) == mod_name
                     or getattr(getattr(mod, n), "__module__", None) not in documented]
            # a name a door gives another module's object under its own name (to tell apart
            # operators several theories share) is plumbing: the object is documented, if at
            # all, under its own name
            names = [n for n in names if getattr(getattr(mod, n), "__name__", n) == n
                     or not (inspect.isclass(getattr(mod, n)) or inspect.isfunction(getattr(mod, n)))]
            names = [n for n in names if id(getattr(mod, n)) not in emitted_objects]
            emitted_objects.update(id(getattr(mod, n)) for n in names)
            lines += ["```{eval-rst}", f".. automodule:: {mod_name}"]
            if names:
                lines.append(f"   :members: {', '.join(names)}")
            lines += ["```", ""]
        _write_if_changed(os.path.join(API_DIR, page), "\n".join(lines))
    index += ["```", ""]
    _write_if_changed(os.path.join(API_DIR, "index.md"), "\n".join(index))


def _write_if_changed(path: str, text: str) -> None:
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            if f.read() == text:
                return
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)


_write_api_pages()


def linkcode_resolve(domain, info):
    """Link each API entry to its source on GitHub."""
    if domain != "py" or not info.get("module"):
        return None
    import inspect

    try:
        obj = importlib.import_module(info["module"])
        for part in info["fullname"].split("."):
            obj = getattr(obj, part)
        obj = inspect.unwrap(obj)
        path = inspect.getsourcefile(obj)
        lines, start = inspect.getsourcelines(obj)
    except Exception:  # noqa: BLE001 - properties, attributes, C objects
        return None
    if not path:
        return None
    rel = os.path.relpath(path, REPO).replace(os.sep, "/")
    if rel.startswith(".."):
        return None
    return f"{GITHUB}/blob/main/{rel}#L{start}-L{start + len(lines) - 1}"


# --- Markdown written for GitHub -----------------------------------------------------

_FENCE = re.compile(r"^(```|~~~).*?^\1[^\n]*$", re.S | re.M)
_INLINE_CODE = re.compile(r"`[^`\n]+`")
_DISPLAY = re.compile(r"\\\[(.+?)\\\]", re.S)
_INLINE = re.compile(r"\\\((.+?)\\\)", re.S)
_LINK = re.compile(r"(\]\()([^)\s]+)(\))")
_KEEP_LOCAL = (".png", ".jpg", ".jpeg", ".gif", ".svg")


def _outside_code(text: str, fn) -> str:
    """Apply ``fn`` to the parts of ``text`` outside fenced and inline code."""
    out, pos = [], 0
    for m in _FENCE.finditer(text):
        out.append(_outside_inline(text[pos:m.start()], fn))
        out.append(m.group(0))
        pos = m.end()
    out.append(_outside_inline(text[pos:], fn))
    return "".join(out)


def _outside_inline(text: str, fn) -> str:
    out, pos = [], 0
    for m in _INLINE_CODE.finditer(text):
        out.append(fn(text[pos:m.start()]))
        out.append(m.group(0))
        pos = m.end()
    out.append(fn(text[pos:]))
    return "".join(out)


def _math(text: str) -> str:
    """GitHub renders ``\\( \\)`` and ``\\[ \\]``; MyST reads ``$ $`` and ``$$ $$``."""
    text = _DISPLAY.sub(lambda m: "$$" + m.group(1) + "$$", text)
    return _INLINE.sub(lambda m: "$" + m.group(1).strip() + "$", text)


def _links(docname: str, found: set):
    """Relative links to files that are not pages of the site go to GitHub."""
    doc_dir = posixpath.dirname(docname)

    def fix(m):
        target = m.group(2)
        if re.match(r"^[a-z][a-z0-9+.-]*:", target, re.I) or target.startswith("#"):
            return m.group(0)
        path, _, anchor = target.partition("#")
        if path.lower().endswith(_KEEP_LOCAL):
            return m.group(0)
        if path.startswith("/"):  # from the repository root
            rel = posixpath.normpath(path.lstrip("/"))
            if rel.endswith(".md") and rel[:-3] in found:
                return m.group(1) + posixpath.relpath(rel, doc_dir or ".") + (
                    "#" + anchor if anchor else "") + m.group(3)
        else:
            rel = posixpath.normpath(posixpath.join(doc_dir, path))
        if rel.endswith(".md") and rel[:-3] in found:
            return m.group(0)
        if rel.startswith(".."):
            return m.group(0)
        full = os.path.join(REPO, rel)
        kind = "tree" if os.path.isdir(full) else "blob"
        url = f"{GITHUB}/{kind}/main/{rel}" + (f"#{anchor}" if anchor else "")
        return m.group(1) + url + m.group(3)

    return lambda text: _LINK.sub(fix, text)


def _source_read(app, docname, source):
    if docname.startswith("docs/u/api/"):
        return
    links = _links(docname, set(app.env.found_docs))
    source[0] = _outside_code(source[0], lambda t: links(_math(t)))


def setup(app):
    app.connect("source-read", _source_read)
