"""Find a reference design's files in the blade database, by catalogue key.

Blade definitions (layups, aerofoils, materials) are not stored in this public
repository. The examples read them from a local checkout of the blade database
(reference-blades), kept outside version control: a git-ignored ``private_data/``
folder at the root of this repository, or anywhere with ``PRIVATE_DATA_DIR`` pointing
at it. A blade is looked up by its key in the database's ``catalogue.yaml`` (for
example ``iea15``), never by a hard-coded path, so the examples follow the database
when it moves a file. Without the checkout, the code that needs it is skipped.
"""

from __future__ import annotations

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]


class PrivateDataUnavailable(FileNotFoundError):
    """The blade database checkout, or the file asked for, is not on this machine."""


def database_root(repo_root: Path = REPO_ROOT) -> Path:
    """The blade database checkout: ``PRIVATE_DATA_DIR``, else ``private_data/`` here."""
    env = os.environ.get("PRIVATE_DATA_DIR")
    return Path(env) if env else repo_root / "private_data"


def catalogue_input(key: str, fmt: str, repo_root: Path = REPO_ROOT) -> Path:
    """The input file of format ``fmt`` that the catalogue lists for blade ``key``.

    ``catalogue_input("iea15", "precomp_sections")`` is the IEA Wind 15 MW blade's
    PreComp sections file. Raises :class:`PrivateDataUnavailable` when the checkout, the
    key, the format or the file is missing.
    """
    root = database_root(repo_root)
    catalogue = root / "catalogue.yaml"
    if not catalogue.is_file():
        raise PrivateDataUnavailable(
            f"blade {key!r} needs the blade database (reference-blades): clone it to "
            f"{repo_root / 'private_data'} or set PRIVATE_DATA_DIR")
    try:
        import yaml
    except ImportError as exc:  # pragma: no cover - pyyaml comes with requirements/geometry.txt
        raise PrivateDataUnavailable("reading the blade catalogue needs pyyaml") from exc
    entry = (yaml.safe_load(catalogue.read_text(encoding="utf-8")) or {}).get("blades", {}).get(key)
    if not isinstance(entry, dict):
        raise PrivateDataUnavailable(f"{catalogue} has no blade {key!r}")
    for item in entry.get("inputs") or []:
        if isinstance(item, dict) and item.get("format") == fmt:
            path = root / str(entry.get("folder", "")) / str(item["file"])
            if not path.is_file():
                raise PrivateDataUnavailable(f"the catalogue lists {path}, which is not in the checkout")
            return path
    raise PrivateDataUnavailable(f"the catalogue lists no {fmt!r} input for blade {key!r}")
