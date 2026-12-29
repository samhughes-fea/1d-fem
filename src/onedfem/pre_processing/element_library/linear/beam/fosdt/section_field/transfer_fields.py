# pre_processing/element_library/linear/beam/fosdt/section_field/transfer_fields.py
"""The section fields of a member's nodes, taken from the member itself ([R26](docs/r/R26_section_field_beam.md)).

Around each node a piece of the member is cut out, with its own taper, and its ends are moved in every way they
can move. What those motions do to the section at the node are the fields worth keeping there, in the order of the
energy they carry (optimal local spaces of port reduction: Smetana and Patera 2016, SIAM J. Sci. Comput. 38(5))."""

from __future__ import annotations

from typing import Any, List, NamedTuple, Optional, Sequence, Tuple

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

from onedfem.pre_processing.element_library.linear.beam.fosdt.section_field.section_span import SectionOperators

#: Kinds of member end: held in a rigid section (a clamp, a stiff plate), or free to deform.
MEMBER_ENDS = ("rigid", "free")

#: Weights of the six strains ``[xx, yy, zz, yz, xz, xy]`` in the term that stops fields from alternating from node to
#: node. All of the shears with ``x`` would stiffen thick walls that bend along the member.
ALTERNATION = (1.0, 1.0, 1.0, 1.0, 0.1, 0.1)
_LOST = 1e-7                                             # a field this small beside its set is round-off


class _Piece(NamedTuple):
    """Consecutive elements seen from their two end sections: stiffness (2N, 2N) and nodal loads (2N, q)."""

    K: np.ndarray
    F: np.ndarray


def _dense(A) -> np.ndarray:
    return np.asarray(A.toarray() if hasattr(A, "toarray") else A, dtype=np.float64)


def _element(station: SectionOperators, length: float, B0, B1, points, line: np.ndarray) -> _Piece:
    """One element on every nodal unknown. The one-point rule misses fields that alternate from node to node, so
    ``L/12 (e1 - e0)^T C (e1 - e0)`` is added, the part of the exact integral it leaves out, with ``ALTERNATION`` on
    the shears. ``e = B U`` are the strains of each end's section on its own nodes. Read on the middle section
    instead, a curved wall that bends without stretching would seem to stretch where its curvature changes along
    the member. The term is only for finding fields: the beam element does not have it."""
    a, s, c = _dense(station.xx) / length, _dense(station.xs), _dense(station.ss) * length / 4
    J = sp.hstack([-sp.csr_matrix(B0), sp.csr_matrix(B1)], format="csr")
    D = sp.diags(np.tile(np.sqrt(ALTERNATION), J.shape[0] // 6))
    e, o = (s + s.T) / 2, (s - s.T) / 2
    f = length / 2 * line
    K = np.block([[a - e + c, -a - o + c], [-a + o + c, a + e + c]])
    return _Piece(K + length / 12 * _dense(J.T @ (D @ sp.csr_matrix(points) @ D) @ J), np.vstack([f, f]))


def _join(a: _Piece, b: _Piece) -> _Piece:
    """Two pieces end to end, the section between them eliminated."""
    N = len(a.K) // 2
    R = np.hstack([a.K[N:, :N], b.K[:N, N:]])
    X = sla.solve(a.K[N:, N:] + b.K[:N, :N], np.hstack([R, a.F[N:] + b.F[:N]]), assume_a="pos")
    K = sla.block_diag(a.K[:N, :N], b.K[N:, N:]) - R.T @ X[:, :2 * N]
    return _Piece(0.5 * (K + K.T), np.vstack([a.F[:N], b.F[N:]]) - R.T @ X[:, 2 * N:])


def _chain(pieces: Sequence[_Piece]) -> _Piece:
    out = pieces[0]
    for p in pieces[1:]:
        out = _join(out, p)
    return out


def _side(piece: _Piece, at_end: bool, kind: str, P_outer: np.ndarray, outer_load: np.ndarray):
    """A piece as the node at its second section feels it: ``(A, coupling, own, rigid, load)``, the stiffness at
    the node, what couples it to the outer section's motions, their own stiffness, the rigid ones among them and
    the load on the node. A free outer end is eliminated and has no motions."""
    N = len(piece.K) // 2
    A, C, D = piece.K[N:, N:], piece.K[N:, :N], piece.K[:N, :N]
    f, g = piece.F[N:], piece.F[:N]
    if not at_end:
        return A, C, D, P_outer, f
    if kind == "rigid":
        return A, C @ P_outer, P_outer.T @ D @ P_outer, np.eye(6), f
    X = sla.solve(D, np.hstack([C.T, g + outer_load]), assume_a="pos")
    return A - C @ X[:, :N], np.zeros((N, 0)), np.zeros((0, 0)), np.zeros((0, 6)), f - C @ X[:, N:]


def _turned(piece: _Piece) -> _Piece:
    """The piece with its two end sections exchanged."""
    N = len(piece.K) // 2
    ix = np.r_[N:2 * N, 0:N]
    return _Piece(piece.K[np.ix_(ix, ix)], piece.F[ix])


def transfer_fields(stations: Sequence[SectionOperators], rigid: Sequence[np.ndarray], strains: Sequence[Any],
                    points: Sequence[Any], lengths: Sequence[float], reach: float, n_fields: int, *, ends: Tuple[str, str] = ("rigid", "rigid"),
                    line_loads: Optional[Sequence[np.ndarray]] = None,
                    end_loads: Optional[Tuple[Optional[np.ndarray], Optional[np.ndarray]]] = None) -> List[np.ndarray]:
    """The fields ``Phi`` (N, n) of every node of one member, for ``SectionSpan``.

    Each node has, in this order: the six rigid motions as given; up to six fields that appear when the ends of
    its piece move as rigid sections; the strongest further fields its piece's ends can put there, ``n_fields``
    in all; and, for each load that acts within its reach, the piece's own answer to it. Near an end there may be
    fewer. Each field after the sixth has a unit largest entry.

    Parameters
    ----------
    stations : sequence
        One per element, the station ``SectionSpan`` takes.
    rigid : sequence
        One more than ``stations``: each node's rigid motions, (N, 6), on its own section.
    strains : sequence
        One more than ``stations``: the strain each node's own section has at its points when its unknowns move,
        (6p, N), six rows ``[xx, yy, zz, yz, xz, xy]`` a point, on that node's mesh and without a taper's drift.
    points : sequence
        One per element, (6p, 6p): the material stiffness of the station's points times their share of the area.
    lengths : sequence
        The elements' lengths.
    reach : float
        How far the piece extends each side of a node, or to the member's end if that is nearer. About four
        times the section's width has been enough for 16 fields; a shorter piece needs more fields.
    n_fields : int
        Fields kept at a node before those of the loads, at least 6.
    ends : tuple
        ``"rigid"`` or ``"free"`` for the first and the last node. A rigid end keeps the rigid motions only.
    line_loads : sequence, optional
        Per element, (N, q): ``q`` loads per unit length on the section's unknowns, constant along it.
    end_loads : tuple, optional
        (N, q) on the first and on the last section, or None; for a free end. A load on a free end or on part
        of a wall is not among the motions of a piece's ends, so give it here.

    Notes
    -----
    Dense: every element costs one factorisation of the section's ``N`` unknowns for each element in reach, so it
    is for sections of up to a few thousand unknowns.
    """
    n_el, N = len(stations), stations[0].size
    if len(rigid) != n_el + 1 or len(lengths) != n_el:
        raise ValueError(f"{n_el} stations need {n_el} lengths and {n_el + 1} sets of rigid motions, "
                         f"got {len(lengths)} and {len(rigid)}")
    if len(strains) != n_el + 1 or len(points) != n_el:
        raise ValueError(f"{n_el} stations need {n_el} sets of points and the strains of {n_el + 1} nodes, "
                         f"got {len(points)} and {len(strains)}")
    rows = points[0].shape[0]
    if rows % 6 or any(B.shape != (rows, N) for B in strains) or any(C.shape != (rows, rows) for C in points):
        raise ValueError("strains need six rows a point and one column an unknown, the same points at every node")
    if n_fields < 6 or reach <= 0.0:
        raise ValueError("n_fields must be at least 6 and reach positive")
    if any(kind not in MEMBER_ENDS for kind in ends):
        raise ValueError(f"ends must be of {MEMBER_ENDS}, got {ends!r}")
    given = [f for f in (*(line_loads or ()), *(end_loads or ())) if f is not None]
    q = {np.reshape(f, (N, -1)).shape[1] for f in given}
    if len(q) > 1 or (line_loads is not None and len(line_loads) != n_el):
        raise ValueError("line_loads need one array per element, and every load array the same number of columns")
    none = np.zeros((N, q.pop() if q else 0))
    line = [none] * n_el if line_loads is None else [np.reshape(f, (N, -1)) for f in line_loads]
    tips = [none if f is None else np.reshape(f, (N, -1)) for f in (end_loads or (None, None))]
    for kind, f in zip(ends, tips):
        if kind == "rigid" and np.any(f):
            raise ValueError("a load on a rigid end acts through its rigid motions: apply it to them")
    P = [np.asarray(p, dtype=np.float64) for p in rigid]
    pieces = [_element(*e) for e in zip(stations, lengths, strains, strains[1:], points, line)]
    x = np.r_[0.0, np.cumsum(lengths)]
    slack = 1e-9 * x[-1]
    out: List[np.ndarray] = []
    for i in range(n_el + 1):
        if (i == 0 and ends[0] == "rigid") or (i == n_el and ends[1] == "rigid"):
            out.append(P[i])
            continue
        lo = int(np.flatnonzero(x <= max(x[i] - reach, 0.0) + slack)[-1])
        hi = int(np.flatnonzero(x >= min(x[i] + reach, x[-1]) - slack)[0])
        sides = []
        if i > 0:
            sides.append(_side(_chain(pieces[lo:i]), lo == 0, ends[0], P[lo], tips[0]))
        if i < n_el:
            sides.append(_side(_turned(_chain(pieces[i:hi])), hi == n_el, ends[1], P[hi], tips[1]))
        load = sum(s[4] for s in sides)
        if i in (0, n_el):
            load = load + tips[0 if i == 0 else 1]
        out.append(_node_fields(sides, load, P[i], n_fields))
    return out


def _node_fields(sides, load: np.ndarray, P: np.ndarray, n_fields: int) -> np.ndarray:
    """The fields of one node from the pieces on its sides."""
    A = sum(s[0] for s in sides)
    c = np.linalg.cholesky(0.5 * (A + A.T))              # the energy of a field at the node is |c^T field|^2
    basis = np.linalg.qr(c.T @ P)[0]

    def new(fields: np.ndarray, most: int, ranked: bool = True) -> np.ndarray:
        """The strongest directions of ``fields`` outside ``basis``, orthonormal in energy."""
        Y = c.T @ fields
        size = np.linalg.norm(Y, axis=0)
        Y = Y if ranked else Y[:, size > 0.0] / size[size > 0.0]
        for _ in range(2):
            Y = Y - basis @ (basis.T @ Y)
        if not Y.size or most <= 0:
            return basis[:, :0]
        u, s, _ = np.linalg.svd(Y, full_matrices=False)
        return u[:, s > _LOST * max(float(size.max()) if ranked else 1.0, 1e-300)][:, :most]

    C = np.hstack([s[1] for s in sides])
    if C.shape[1]:
        X = -sla.cho_solve((c, True), C)
        ends_rigid = sla.block_diag(*[s[3] for s in sides])
        basis = np.hstack([basis, new(X @ ends_rigid, min(6, n_fields - 6))])
        W = sla.block_diag(*[s[2] for s in sides]) + C.T @ X       # the energy an end motion stores in the piece
        w, V = np.linalg.eigh(0.5 * (W + W.T))
        kept = w > 1e-10 * w[-1]
        basis = np.hstack([basis, new(X @ (V[:, kept] / np.sqrt(w[kept])), n_fields - basis.shape[1])])
    if np.any(load):
        basis = np.hstack([basis, new(sla.cho_solve((c, True), load), load.shape[1], ranked=False)])
    fields = sla.solve_triangular(c.T, basis[:, 6:], lower=False)
    return np.hstack([P, fields / np.abs(fields).max(axis=0, initial=1e-300)])
