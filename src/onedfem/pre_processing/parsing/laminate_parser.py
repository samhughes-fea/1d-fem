# pre_processing/parsing/laminate_parser.py
"""Parse ``laminate.txt``: ply materials and wall laminates for thin-walled sections.

File layout (comments start with ``#``)::

    [Ply_Material]
    [material_id] [E1] [E2] [G12] [nu12] [G13] [G23]          # optional 8th column [rho]
    1  140e9 10e9 5e9 0.3 5e9 3.5e9

    [Laminate]
    [laminate_id] [ply] [material_id] [angle_deg] [thickness]
    1  1  1   0.0  0.125e-3
    1  2  1  90.0  0.125e-3

    [Laminate_Offset]                                         # optional
    [laminate_id] [offset]
    1  -0.004

    [Laminate_Fixed_Surface]                                  # optional
    [laminate_id] [fixed_surface]
    1  top

Plies are numbered 1..n within each laminate, bottom ply first. ``[Laminate_Offset]``
gives the height of a laminate's mid-plane above its wall's reference line (along the
wall normal); laminates not listed have none. ``[Laminate_Fixed_Surface]`` names the
surface a laminate keeps in place when a ply thickens, for ply-thickness sensitivities
(``layup_sensitivity.txt``): ``mid-plane`` (the default: its offset is held), ``top`` (the
face its last ply ends on, the outer mould line of a blade's skins and caps) or
``bottom``. It changes no analysis. Materials become laminate-constitutive-model
``MaterialCard`` objects and plies its ``Ply(material, thickness, angle)`` (through the section provider's
``card_from_constants`` and ``make_ply``). See
docs/u/U6_thin_walled_section_input.md.
"""

from __future__ import annotations

from typing import Dict, List, Sequence, Tuple

from onedfem.sections import section_import

PLY_MATERIAL_HEADER = "[ply_material]"
LAMINATE_HEADER = "[laminate]"
LAMINATE_OFFSET_HEADER = "[laminate_offset]"
LAMINATE_FIXED_SURFACE_HEADER = "[laminate_fixed_surface]"
_HEADERS = (PLY_MATERIAL_HEADER, LAMINATE_HEADER, LAMINATE_OFFSET_HEADER, LAMINATE_FIXED_SURFACE_HEADER)

PLY_MATERIAL_SUBHEADER = ["[material_id]", "[E1]", "[E2]", "[G12]", "[nu12]", "[G13]", "[G23]"]
PLY_MATERIAL_SUBHEADER_RHO = PLY_MATERIAL_SUBHEADER + ["[rho]"]
LAMINATE_SUBHEADER = ["[laminate_id]", "[ply]", "[material_id]", "[angle_deg]", "[thickness]"]
LAMINATE_OFFSET_SUBHEADER = ["[laminate_id]", "[offset]"]
LAMINATE_FIXED_SURFACE_SUBHEADER = ["[laminate_id]", "[fixed_surface]"]
#: the section provider's ``LayupParameter.fixed_surface`` names
FIXED_SURFACES = ("mid-plane", "top", "bottom")


def preprocess_lines(filepath: str) -> List[str]:
    """Stripped non-empty lines with ``#`` comments (whole-line or trailing) removed."""
    out: List[str] = []
    with open(filepath, "r", encoding="utf-8") as fh:
        for ln in fh:
            ln = ln.split("#", 1)[0].strip()
            if ln:
                out.append(ln)
    return out


def split_blocks(lines: Sequence[str], headers: Sequence[str]) -> Dict[str, Tuple[str, List[str]]]:
    """Split lines into ``{header: (subheader_line, data_lines)}`` for the known block headers.

    A block header is a line equal (case-insensitive) to one of ``headers``. Each
    header may appear once and must be followed by a sub-header line.
    """
    known = {h.lower() for h in headers}
    blocks: Dict[str, Tuple[str, List[str]]] = {}
    current = None
    for ln in lines:
        key = ln.lower()
        if key in known:
            if key in blocks:
                raise ValueError(f"Duplicate {ln} block")
            blocks[key] = ("", [])
            current = key
            continue
        if current is None:
            raise ValueError(f"Line outside any known block {sorted(known)}: {ln!r}")
        sub, rows = blocks[current]
        if not sub:
            blocks[current] = (ln, rows)
        else:
            rows.append(ln)
    for key, (sub, _) in blocks.items():
        if not sub:
            raise ValueError(f"Block {key} has no sub-header")
    return blocks


def tokens_match(line: str, expected: Sequence[str]) -> bool:
    return [t.lower() for t in line.split()] == [e.lower() for e in expected]


def to_float(tok: str, what: str, line: str) -> float:
    try:
        return float(tok)
    except ValueError as exc:
        raise TypeError(f"Bad {what} in line {line!r}: {exc}") from exc


def to_int(tok: str, what: str, line: str) -> int:
    try:
        return int(tok)
    except ValueError as exc:
        raise TypeError(f"Bad {what} in line {line!r}: {exc}") from exc


def material_key(material):
    """What makes two ply materials the same in ``laminate.txt``: a laminate-constitutive-model
    card's elastic constants and density (its name and strengths are not in the file)."""
    elastic = getattr(material, "elastic", None)
    return material if elastic is None else (elastic, float(getattr(material, "density", 0.0) or 0.0))


def parse_ply_materials(sub: str, rows: Sequence[str]) -> Dict[int, MaterialCard]:
    """``{material_id: MaterialCard}`` of a ``[Ply_Material]`` block (laminate-constitutive-model
    cards from the 2D ply constants, through the section provider's ``card_from_constants``)."""
    card_from_constants = section_import("thin_walled", "card_from_constants")
    if tokens_match(sub, PLY_MATERIAL_SUBHEADER_RHO):
        ncol = 8
    elif tokens_match(sub, PLY_MATERIAL_SUBHEADER):
        ncol = 7
    else:
        raise ValueError(
            "[Ply_Material] sub-header must be (case-insensitive): "
            f"{' '.join(PLY_MATERIAL_SUBHEADER)} [optional [rho]]"
        )
    mats: Dict[int, MaterialCard] = {}
    for ln in rows:
        parts = ln.split()
        if len(parts) != ncol:
            raise ValueError(f"Malformed [Ply_Material] row (expected {ncol} columns): {ln!r}")
        mid = to_int(parts[0], "material_id", ln)
        if mid in mats:
            raise ValueError(f"Duplicate material_id: {mid}")
        E1, E2, G12, nu12, G13, G23 = (to_float(t, "material value", ln) for t in parts[1:7])
        rho = to_float(parts[7], "rho", ln) if ncol == 8 else 0.0
        mats[mid] = card_from_constants(E1=E1, E2=E2, G12=G12, nu12=nu12, G13=G13, G23=G23, rho=rho)
    if not mats:
        raise ValueError("[Ply_Material] block has no rows")
    return mats


def parse_laminate_offsets(sub: str, rows: Sequence[str]) -> Dict[int, float]:
    """``{laminate_id: offset}`` of a ``[Laminate_Offset]`` block."""
    if not tokens_match(sub, LAMINATE_OFFSET_SUBHEADER):
        raise ValueError(
            f"[Laminate_Offset] sub-header must be (case-insensitive): {' '.join(LAMINATE_OFFSET_SUBHEADER)}"
        )
    out: Dict[int, float] = {}
    for ln in rows:
        parts = ln.split()
        if len(parts) != 2:
            raise ValueError(f"Malformed [Laminate_Offset] row (expected 2 columns): {ln!r}")
        lid = to_int(parts[0], "laminate_id", ln)
        if lid in out:
            raise ValueError(f"Duplicate [Laminate_Offset] laminate_id: {lid}")
        out[lid] = to_float(parts[1], "offset", ln)
    return out


def parse_laminates(sub: str, rows: Sequence[str], materials: Dict[int, MaterialCard],
                    offsets: Dict[int, float] | None = None) -> Dict[int, WallLaminate]:
    make_ply = section_import("thin_walled", "make_ply")
    WallLaminate = section_import("thin_walled", "WallLaminate")
    if not tokens_match(sub, LAMINATE_SUBHEADER):
        raise ValueError(
            f"[Laminate] sub-header must be (case-insensitive): {' '.join(LAMINATE_SUBHEADER)}"
        )
    by_lam: Dict[int, Dict[int, object]] = {}
    for ln in rows:
        parts = ln.split()
        if len(parts) != 5:
            raise ValueError(f"Malformed [Laminate] row (expected 5 columns): {ln!r}")
        lid = to_int(parts[0], "laminate_id", ln)
        k = to_int(parts[1], "ply", ln)
        mid = to_int(parts[2], "material_id", ln)
        angle = to_float(parts[3], "angle_deg", ln)
        t = to_float(parts[4], "thickness", ln)
        if mid not in materials:
            raise ValueError(f"Laminate {lid} ply {k} uses unknown material_id {mid}")
        plies = by_lam.setdefault(lid, {})
        if k in plies:
            raise ValueError(f"Laminate {lid} has duplicate ply {k}")
        plies[k] = make_ply(materials[mid], t, angle)
    if not by_lam:
        raise ValueError("[Laminate] block has no rows")
    out: Dict[int, WallLaminate] = {}
    for lid, plies in by_lam.items():
        order = sorted(plies)
        if order != list(range(1, len(order) + 1)):
            raise ValueError(f"Laminate {lid} plies must be numbered 1..{len(order)}, got {order}")
        offset = (offsets or {}).get(lid, 0.0)
        out[lid] = WallLaminate([plies[k] for k in order], offset=offset) if offset else WallLaminate(
            [plies[k] for k in order])
    unknown = sorted(set(offsets or {}) - set(out))
    if unknown:
        raise ValueError(f"[Laminate_Offset] names unknown laminate_id {unknown}")
    return out


def parse_laminate_file(filepath: str) -> Dict[int, WallLaminate]:
    """Read ``laminate.txt`` and return ``{laminate_id: WallLaminate}``."""
    blocks = split_blocks(preprocess_lines(filepath), _HEADERS)
    for h in (PLY_MATERIAL_HEADER, LAMINATE_HEADER):
        if h not in blocks:
            raise ValueError(f"Missing {h} block in {filepath}")
    materials = parse_ply_materials(*blocks[PLY_MATERIAL_HEADER])
    offsets = parse_laminate_offsets(*blocks[LAMINATE_OFFSET_HEADER]) if LAMINATE_OFFSET_HEADER in blocks else None
    laminates = parse_laminates(*blocks[LAMINATE_HEADER], materials, offsets)
    unknown = sorted(set(_fixed_surfaces(blocks)) - set(laminates))
    if unknown:
        raise ValueError(f"[Laminate_Fixed_Surface] names unknown laminate_id {unknown}")
    return laminates


def _fixed_surfaces(blocks) -> Dict[int, str]:
    if LAMINATE_FIXED_SURFACE_HEADER not in blocks:
        return {}
    sub, rows = blocks[LAMINATE_FIXED_SURFACE_HEADER]
    if not tokens_match(sub, LAMINATE_FIXED_SURFACE_SUBHEADER):
        raise ValueError("[Laminate_Fixed_Surface] sub-header must be (case-insensitive): "
                         f"{' '.join(LAMINATE_FIXED_SURFACE_SUBHEADER)}")
    out: Dict[int, str] = {}
    for ln in rows:
        parts = ln.split()
        if len(parts) != 2:
            raise ValueError(f"Malformed [Laminate_Fixed_Surface] row (expected 2 columns): {ln!r}")
        lid, surface = to_int(parts[0], "laminate_id", ln), parts[1].lower()
        if lid in out:
            raise ValueError(f"Duplicate [Laminate_Fixed_Surface] laminate_id: {lid}")
        if surface not in FIXED_SURFACES:
            raise ValueError(f"[Laminate_Fixed_Surface] of laminate {lid} must be one of {FIXED_SURFACES}, "
                             f"got {parts[1]!r}")
        out[lid] = surface
    return out


def parse_laminate_fixed_surfaces(filepath: str) -> Dict[int, str]:
    """``{laminate_id: "mid-plane", "top" or "bottom"}`` of the ``[Laminate_Fixed_Surface]`` block
    of ``laminate.txt`` (empty without it): the surface a laminate keeps in place when a ply
    thickens."""
    return _fixed_surfaces(split_blocks(preprocess_lines(filepath), _HEADERS))


def parse_ply_material_file(filepath: str) -> Dict[int, MaterialCard]:
    """Read only the ``[Ply_Material]`` block of ``laminate.txt``: ``{material_id: MaterialCard}``."""
    blocks = split_blocks(preprocess_lines(filepath), _HEADERS)
    if PLY_MATERIAL_HEADER not in blocks:
        raise ValueError(f"Missing {PLY_MATERIAL_HEADER} block in {filepath}")
    return parse_ply_materials(*blocks[PLY_MATERIAL_HEADER])


def _ply_constants(card) -> tuple:
    e = card.elastic
    return (e.E1, e.E2, e.G12, e.v12, e.G13, e.G23, float(card.density or 0.0))


def format_laminate_file(laminates: Dict[int, WallLaminate], fixed_surfaces: Dict[int, str] | None = None) -> str:
    """Text of a ``laminate.txt`` for ``{laminate_id: WallLaminate}``.

    Ply materials are numbered from 1 in order of first use (materials with the same
    constants and density share an id); the file keeps a card's 2D ply constants
    (``E1 E2 G12 nu12 G13 G23``) and density. The file has no shear correction column, so every laminate must use the
    default 5/6. Laminates with an ``offset`` are listed in a ``[Laminate_Offset]``
    block, and those that ``fixed_surfaces`` says keep another surface than their mid-plane
    in a ``[Laminate_Fixed_Surface]`` block.
    """
    DEFAULT_SHEAR_CORRECTION = section_import("thin_walled", "DEFAULT_SHEAR_CORRECTION")

    mat_id: Dict[object, int] = {}
    mat_of: Dict[object, MaterialCard] = {}
    rows = []
    for lid, lam in laminates.items():
        if abs(lam.shear_correction - DEFAULT_SHEAR_CORRECTION) > 1e-12:
            raise ValueError(f"laminate {lid}: laminate.txt has no shear correction column (needs 5/6)")
        for k, ply in enumerate(lam.lcm_plies, start=1):
            key = material_key(ply.material)
            mid = mat_id.setdefault(key, len(mat_id) + 1)
            mat_of.setdefault(key, ply.material)
            rows.append(f"{lid} {k} {mid} {float(ply.angle)!r} {float(ply.thickness)!r}\n")
    mats = "".join(
        f"{mid} " + " ".join(repr(float(v)) for v in _ply_constants(mat_of[key])) + "\n"
        for key, mid in mat_id.items())
    offsets = "".join(f"{lid} {float(lam.offset)!r}\n" for lid, lam in laminates.items()
                      if float(getattr(lam, "offset", 0.0)) != 0.0)
    tail = ("\n[Laminate_Offset]\n" + " ".join(LAMINATE_OFFSET_SUBHEADER) + "\n" + offsets) if offsets else ""
    held = "".join(f"{lid} {surface}\n" for lid, surface in (fixed_surfaces or {}).items() if surface != "mid-plane")
    if held:
        tail += "\n[Laminate_Fixed_Surface]\n" + " ".join(LAMINATE_FIXED_SURFACE_SUBHEADER) + "\n" + held
    return ("[Ply_Material]\n" + " ".join(PLY_MATERIAL_SUBHEADER_RHO) + "\n" + mats
            + "\n[Laminate]\n" + " ".join(LAMINATE_SUBHEADER) + "\n" + "".join(rows) + tail)
