# onedfem/pre_processing/mode_basis_supports.py
"""Supports of mode-basis beams: ``mode_basis_support.txt`` (R23, E2).

A support of a ``LinearGeneralisedModeBeamElement3D`` beam holds ``R q = 0`` at a node, with
``R`` the provider's support rows (``ModeBasis.support_rows``)::

    [Mode_Basis_Support]
    [node_id] [kind]
    0   diaphragm
    16  fork

``clamp`` holds every field and ``warping_free`` the six plane-section motions: both are
plain DOFs. ``diaphragm`` (a rib: the in-plane shape of the section is held, its in-plane
motion is rigid) and ``fork`` (all in-plane motion held, the axial motion free) are
combinations of the extra amplitudes. At such a node the extra DOFs are turned to a
*support frame*: an orthogonal ``Q`` with ``q_extra = Q z``, whose last ``k`` coordinates
are the held combinations. The element builds its matrices in that frame (``node_frames``),
and the job holds those coordinates (``holds``), so every solver sees plain held DOFs.
The results at that node give ``z``, not ``q_extra`` (``q_extra = Q z``).
"""

from __future__ import annotations

import logging
import os
from typing import Dict, List, Optional, Tuple

import numpy as np

from onedfem.pre_processing.element_library import NODE_FRAMES_KEY
from onedfem.pre_processing.parsing import preprocess_lines, split_blocks, to_int, tokens_match

log = logging.getLogger(__name__)

MODE_BASIS_SUPPORT_FILE = "mode_basis_support.txt"
HOLDS_KEY = "mode_basis_support_holds"
SUPPORT_KINDS = ("clamp", "warping_free", "diaphragm", "fork")
_HEADER = "[mode_basis_support]"
_SUB = ["[node_id]", "[kind]"]
_RANK_TOL = 1e-10


def parse_mode_basis_support(filepath: str) -> Dict[int, str]:
    """Return ``{node_id: kind}``."""
    blocks = split_blocks(preprocess_lines(filepath), [_HEADER])
    if _HEADER not in blocks:
        raise ValueError(f"Missing [Mode_Basis_Support] block in {filepath}")
    sub, rows = blocks[_HEADER]
    if not tokens_match(sub, _SUB):
        raise ValueError(f"[Mode_Basis_Support] sub-header must be: {' '.join(_SUB)}")
    out: Dict[int, str] = {}
    for ln in rows:
        parts = ln.split()
        if len(parts) != 2:
            raise ValueError(f"Malformed [Mode_Basis_Support] row (expected 2 columns): {ln!r}")
        node, kind = to_int(parts[0], "node_id", ln), parts[1].lower()
        if kind not in SUPPORT_KINDS:
            raise ValueError(f"[kind] must be one of {', '.join(SUPPORT_KINDS)}: {ln!r}")
        if node in out:
            raise ValueError(f"Duplicate node_id in [Mode_Basis_Support]: {node}")
        out[node] = kind
    return out


def support_frame(mode_basis, kind: str) -> Tuple[Optional[np.ndarray], List[int]]:
    """``(Q, holds)`` of a support of ``kind`` on ``mode_basis``.

    ``Q`` is the ``(n - 6, n - 6)`` orthogonal support frame of the extra amplitudes, or ``None``
    when the support holds plain DOFs. ``holds`` are the node's DOF indices (0-based, the six
    plane-section motions first) to hold at zero.
    """
    n = int(mode_basis.n)
    if kind == "clamp":
        return None, list(range(n))
    if kind == "warping_free":
        return None, list(range(6))
    if kind not in SUPPORT_KINDS:
        raise ValueError(f"unknown support kind {kind!r}; expected one of {SUPPORT_KINDS}")
    R = np.asarray(mode_basis.support_rows(kind), dtype=np.float64)
    plane = R[:, :6]
    scale = max(float(np.abs(R).max()), 1e-300)
    # the in-plane rigid motions a fork holds (two translations and the twist, in whatever
    # axes the basis is in); a diaphragm holds none of the plane-section motions
    held_plane = [j for j in range(6) if np.abs(plane[:, j]).max() > 1e-8 * scale]
    if kind == "diaphragm" and held_plane:
        raise ValueError(f"the provider's diaphragm rows involve plane-section motions {held_plane}")
    if len(held_plane) > 3:
        raise ValueError(f"the provider's {kind} rows involve plane-section motions {held_plane}; "
                         "a support frame holds at most the three in-plane rigid motions")
    Re = R[:, 6:]
    if Re.shape[1] == 0:
        return None, held_plane
    _, s, Vt = np.linalg.svd(Re, full_matrices=True)
    k = int(np.sum(s > _RANK_TOL * max(float(s.max(initial=0.0)), 1e-300)))
    Q = np.vstack([Vt[k:], Vt[:k]]).T          # free coordinates first, held ones last
    holds = held_plane + [6 + j for j in range(Re.shape[1] - k, Re.shape[1])]
    return Q, holds


def attach_mode_basis_supports(job_dir: str, element_dictionary: dict, section_per_element) -> dict:
    """Return ``element_dictionary`` with the support frames and holds of ``mode_basis_support.txt``.

    Adds ``NODE_FRAMES_KEY`` (``{node_id: Q}``, frames only where a support needs one) and
    ``HOLDS_KEY`` (``{node_id: [dof indices]}``). The basis is the one of the mode-basis
    elements at the node (all of them share it).
    """
    path = os.path.join(job_dir, MODE_BASIS_SUPPORT_FILE)
    if not os.path.exists(path):
        return element_dictionary
    supports = parse_mode_basis_support(path)
    conn = np.asarray(element_dictionary["connectivity"])
    ids = list(np.asarray(element_dictionary["ids"]).ravel())
    basis_at: Dict[int, object] = {}
    from onedfem.sections import from_provider

    for row, nodes in enumerate(conn):
        sa = section_per_element[row] if section_per_element is not None else None
        # the basis in 1d-fem's beam axes, as the elements read it
        mb = getattr(from_provider(sa), "mode_basis", None) if sa is not None else None
        if mb is None:
            continue
        for node in (int(nodes[0]), int(nodes[1])):
            basis_at.setdefault(node, mb)
    missing = sorted(n for n in supports if n not in basis_at)
    if missing:
        raise ValueError(f"mode_basis_support.txt names nodes {missing} that no mode-basis element "
                         f"({len(ids)} elements) touches")
    frames: Dict[int, np.ndarray] = {}
    holds: Dict[int, List[int]] = {}
    for node, kind in supports.items():
        Q, h = support_frame(basis_at[node], kind)
        if Q is not None:
            frames[node] = Q
        holds[node] = h
    log.info("mode-basis supports at %d nodes (%d with a support frame)", len(holds), len(frames))
    return {**element_dictionary, NODE_FRAMES_KEY: frames, HOLDS_KEY: holds}


def merge_holds(prescribed: Optional[dict], holds: Dict[int, List[int]], dof_per_node: int) -> Optional[dict]:
    """``prescribed`` (``{'global_dof', 'value'}`` or ``None``) with the support holds added at zero."""
    dofs = [node * dof_per_node + j for node, h in holds.items() for j in h]
    if not dofs:
        return prescribed
    g = np.asarray(dofs, dtype=int)
    v = np.zeros(len(dofs))
    if prescribed is None:
        return {"global_dof": g, "value": v}
    old_g = np.asarray(prescribed["global_dof"], dtype=int)
    keep = ~np.isin(g, old_g)
    return {**prescribed, "global_dof": np.concatenate([old_g, g[keep]]),
            "value": np.concatenate([np.asarray(prescribed["value"], dtype=float), v[keep]])}


def mesh_warnings(element_dictionary: dict, grid_dictionary: dict, nodes_of_interest) -> List[str]:
    """Warnings for mode-basis elements at ``nodes_of_interest`` longer than a quarter of the
    shortest decay length the basis keeps (R23, mesh check)."""
    sections = element_dictionary.get("section_analysis_per_element")
    if sections is None:
        return []
    coords = np.asarray(grid_dictionary["coordinates"], dtype=float)
    conn = np.asarray(element_dictionary["connectivity"])
    ids = np.asarray(element_dictionary["ids"]).ravel()
    nodes = {int(n) for n in nodes_of_interest}
    out = []
    for row, sa in enumerate(sections):
        mb = getattr(sa, "mode_basis", None) if sa is not None else None
        if mb is None:
            continue
        lengths = [lab.decay_length for lab in mb.labels if lab.decay_length is not None
                   and np.isfinite(lab.decay_length) and lab.decay_length > 0]
        if not lengths:
            continue
        a, b = int(conn[row][0]), int(conn[row][1])
        if a not in nodes and b not in nodes:
            continue
        L = float(np.linalg.norm(coords[b] - coords[a]))
        if L > 0.25 * min(lengths):
            out.append(f"element {int(ids[row])} (length {L:.4g}) at a support or load is longer than a quarter "
                       f"of the shortest decay length its mode basis keeps ({min(lengths):.4g}); refine it")
    return out
