# pre_processing/element_library/added_mass_matrix.py
"""Added mass in water as a full matrix over stations along the span.

This is a potential-flow model, not a measured frequency in water. 1d-fem takes
the matrices as the caller gives them; it does not compute them.

Labelled model
    ``matrix``: the added mass of the whole plate, as matrices over ``n`` stations
    along the span, with ``w`` the heave velocity of the mid-chord (normal to the
    plate) and ``q`` the pitch rate about the mid-chord line, both read at the
    stations ``span_m``. The fluid's kinetic energy is
    ``T_f = (w @ heave_kg @ w + q @ pitch_kg_m2 @ q) / 2``. Heave and pitch do not
    couple. Unlike ``strip_heave`` the water moved at one station depends on how
    the rest of the beam moves, so one matrix serves every mode.

Where the matrices come from
    The caller hands over ``span_m`` (n,) in metres, ``heave_kg`` (n, n) and,
    optionally, ``pitch_kg_m2`` (n, n). The suite's fluid-load tool
    `bem <https://github.com/samhughes-fea/bem>`_ computes them for a flat plate of
    the blade's outline (``finite_plate_added_mass``, its R8). 1d-fem does not
    import it.

Span positions
    ``span_m`` is the arc length along the beam axis from the first node of the
    first element, which must be one end of a single unbranched chain of straight
    elements (elements may point either way along it). Every station must lie on
    the beam, within ``1e-9`` of its length; a station outside raises.

Weak form
    Each station ``i`` lies in one element at ``xi_i``. Its heave and pitch rows
    are the strip model's (``added_mass`` module notes): ``Phi_h = n^T N_u +
    (r x n)^T N_theta`` and ``Phi_p = e_x^T N_theta``, with the plate's mid-chord
    point ``r`` and normal ``n`` set by ``midchord``, ``chord_direction`` and
    ``heave_local_axis`` as for the strip model, rotated to global DOFs. Stacked
    over the stations, ``G_h`` and ``G_p`` (n, n_dof) give ``w = G_h U'`` and
    ``q = G_p U'``, so ``T_f = U'^T M_a U' / 2`` with
    ``M_a = G_h^T heave_kg G_h + G_p^T pitch_kg_m2 G_p``.
    ``M_a`` couples every bending freedom of the elements that hold a station;
    it is symmetric and positive semi-definite when the matrices are.

Checks of the input (an error, never a silent wrong number)
    ``span_m`` finite and strictly increasing; ``heave_kg`` and ``pitch_kg_m2``
    (n, n), finite, symmetric and positive semi-definite within round-off,
    ``|A - A^T| <= tol`` and ``lambda_min >= -tol`` with
    ``tol = 100 n eps max|lambda|``. The stored matrices are ``(A + A^T)/2``.

Edgewise (optional, off by default)
    ``edgewise_mass_per_length`` ``m_e'`` (kg/m) is the added mass per unit span of
    the section moving along its chord, as the fluid-load tool's
    ``edgewise_added_mass_per_length`` gives it from the section's outline (bem
    62ba7bb, its R7.7 and R7.8; an ellipse of thickness ``tau c`` has
    ``rho pi (tau c / 2)**2``). It is one value for the whole beam, or values at
    the stations ``edgewise_span_m`` (arc length, as ``span_m``), which must be
    given with them and cover the beam; ``m_e'`` is linear between them. Values
    without their stations are refused, so values per station are never taken
    for values per element (bug JI-002). Both may come in ``matrix_file``. It is
    two-dimensional, so it goes on element by element: the motion of the
    mid-chord point along the chord ``t`` is ``e = t . (u + theta x r)``,
    ``Phi_e = t^T N_u + (r x t)^T N_theta``, and
    ``M_a += Phi_e^T Phi_e m_e'(s_g) w_g detJ`` at Gauss points. ``t`` is
    ``chord_direction``, or with none the section axis normal to the heave axis.
    It goes with ``model = matrix`` only; with strips it is refused. Heave and
    edgewise do not couple (a cambered section's cross term is left out; the
    fluid-load tool puts it below 0.5 % of the heave mass on its test blade).

Not counted twice
    The matrix holds all the water the plate moves, the strip's included, so it
    replaces ``strip_heave``: with ``model = matrix`` the strip coefficients
    (``mass_per_length``, ``inertia_per_length``, the deprecated ``rho_fluid``,
    ``chord`` and ``rotary_inertia``) are refused, and matrix input without
    ``model = matrix`` is refused too.

Limits
    Edgewise added mass is zero unless ``edgewise_mass_per_length`` is given; it
    is a little too heavy, since the water that escapes round the tip is left
    out. With no ``chord_direction`` the water acts along the elements' own axes;
    where the twist is in the section tables and not the element frames, give
    ``chord_direction`` per element (a section turned by more than 5 degrees in its
    element warns, bug EL-005). Bending is
    checked on a uniform thin plate (``docs/v/V20_added_mass_matrix.md``). Give
    ``pitch_kg_m2`` only from bem 7af7159f (its PR 44) or later with the sections'
    ``thickness_ratio``: without it bem's pitch inertia is a thin plate's, too heavy
    for thick sections (bem issue 42). A pitch matrix is used with a warning that
    says so. Leaving it out makes twist frequencies read high, since no water then
    resists twist. Straight elements only (rotated and twisted allowed); a curved element
    raises.

Public API
----------
MATRIX_FORMULA, MATRIX_MODEL, MATRIX_SOURCE, PITCH_MATRIX_WARNING, AddedMassMatrix,
AddedMassStation, added_mass_matrix_from_settings, beam_span_layout,
added_mass_stations, edgewise_added_mass, EDGEWISE_FORMULA.
"""

from __future__ import annotations

import os
import warnings
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from onedfem.pre_processing.element_library.added_mass import (
    MATRIX_MODEL,
    _ElementRows,
    _edge_direction_local,
    _heave_and_offset_local,
    _section_pair,
)

__all__ = [
    "EDGEWISE_FORMULA",
    "MATRIX_FORMULA",
    "MATRIX_MODEL",
    "MATRIX_SOURCE",
    "PITCH_MATRIX_WARNING",
    "AddedMassMatrix",
    "AddedMassStation",
    "added_mass_matrix_from_settings",
    "beam_span_layout",
    "added_mass_stations",
    "edgewise_added_mass",
]

MATRIX_FORMULA = "M_a = G_h^T heave_kg G_h + G_p^T pitch_kg_m2 G_p"

EDGEWISE_FORMULA = "; edgewise: sum over Gauss points of Phi_e^T Phi_e m_e' w detJ"

MATRIX_SOURCE = (
    "the caller's span_m, heave_kg and pitch_kg_m2: added mass of the whole plate over "
    "stations along the span (for a flat plate, bem finite_plate_added_mass, its R8)"
)

PITCH_MATRIX_WARNING = (
    "pitch_kg_m2 is used: take it only from bem 7af7159f (its PR 44) or later with the "
    "sections' thickness_ratio given; without it the pitch inertia is a thin plate's, too "
    "heavy for thick sections (bem issue 42)"
)

MATRIX_KEYS = ("span_m", "heave_kg", "pitch_kg_m2", "matrix_file")

EDGEWISE_KEYS = ("edgewise_span_m", "edgewise_mass_per_length")

FILE_KEYS = ("span_m", "heave_kg", "pitch_kg_m2") + EDGEWISE_KEYS

STRIP_KEYS = ("mass_per_length", "inertia_per_length", "rho_fluid", "chord")

SPAN_TOLERANCE = 1e-9


def _square(value, n: int, name: str) -> np.ndarray:
    a = np.array(value, dtype=np.float64)
    if a.shape != (n, n):
        raise ValueError(f"{name} must have shape ({n}, {n}), one row and column per station of span_m; got {a.shape}")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite")
    lam = np.linalg.eigvalsh(0.5 * (a + a.T))
    scale = float(max(np.max(np.abs(lam)), np.max(np.abs(a)))) if a.size else 0.0
    tol = 100.0 * n * np.finfo(np.float64).eps * scale
    asym = float(np.max(np.abs(a - a.T))) if a.size else 0.0
    if asym > tol:
        raise ValueError(f"{name} must be symmetric: largest |A - A^T| is {asym:.3e}, round-off allows {tol:.3e}")
    if lam.size and lam[0] < -tol:
        raise ValueError(
            f"{name} must be positive semi-definite: smallest eigenvalue {lam[0]:.6e}, round-off allows {-tol:.3e}"
        )
    out = 0.5 * (a + a.T)
    out.setflags(write=False)
    return out


@dataclass(frozen=True)
class AddedMassMatrix:
    """Added mass over stations along the span (module notes), checked on construction.

    ``span_m`` (n,) is arc length along the beam from its first node;
    ``heave_kg`` (n, n) and ``pitch_kg_m2`` (n, n, optional) the caller's matrices.
    ``midchord`` and ``chord_direction`` are one ``(X, Y)`` pair in the blade frame
    B or ``(n_elem, 2)``, and ``heave_local_axis`` the heave axis when
    ``chord_direction`` is unset, all as for the strip model. ``matrix_source`` is
    the caller's label of where the matrices came from, written with the results.
    """

    span_m: Any
    heave_kg: Any
    pitch_kg_m2: Any = None
    midchord: Any = (0.0, 0.0)
    chord_direction: Any = None
    heave_local_axis: str = "z"
    matrix_source: str = ""
    model: str = MATRIX_MODEL
    edgewise_mass_per_length: Any = None
    edgewise_span_m: Any = None

    def __post_init__(self):
        if str(self.model).strip().lower() != MATRIX_MODEL:
            raise ValueError(f"AddedMassMatrix is the {MATRIX_MODEL!r} model; got {self.model!r}")
        span = np.array(self.span_m, dtype=np.float64)
        if span.ndim != 1 or span.size < 1:
            raise ValueError(f"span_m must be one or more stations (n,); got shape {span.shape}")
        if not np.all(np.isfinite(span)):
            raise ValueError("span_m must be finite")
        if np.any(np.diff(span) <= 0.0):
            raise ValueError("span_m must be strictly increasing")
        span.setflags(write=False)
        n = span.size
        object.__setattr__(self, "span_m", span)
        object.__setattr__(self, "heave_kg", _square(self.heave_kg, n, "heave_kg"))
        if self.pitch_kg_m2 is not None:
            object.__setattr__(self, "pitch_kg_m2", _square(self.pitch_kg_m2, n, "pitch_kg_m2"))
            if np.any(self.pitch_kg_m2):
                warnings.warn(PITCH_MATRIX_WARNING, UserWarning, stacklevel=3)
        axis = str(self.heave_local_axis).strip().lower()
        if axis not in ("y", "z"):
            raise ValueError(f"heave_local_axis must be 'y' or 'z', got {self.heave_local_axis!r}")
        object.__setattr__(self, "heave_local_axis", axis)
        object.__setattr__(self, "midchord", _pairs(self.midchord, "midchord"))
        if self.chord_direction is not None:
            t = _pairs(self.chord_direction, "chord_direction")
            norm = np.linalg.norm(t, axis=-1, keepdims=True)
            if np.any(norm == 0.0):
                raise ValueError("chord_direction must not be zero")
            t = t / norm
            t.setflags(write=False)
            object.__setattr__(self, "chord_direction", t)
        object.__setattr__(self, "matrix_source", str(self.matrix_source or ""))
        self._check_edgewise()

    def _check_edgewise(self) -> None:
        m_e, at = self.edgewise_mass_per_length, self.edgewise_span_m
        if m_e is None:
            if at is not None:
                raise ValueError("edgewise_span_m goes with edgewise_mass_per_length")
            return
        values = np.array(m_e, dtype=np.float64)
        if values.ndim > 1 or not np.all(np.isfinite(values)) or np.any(values < 0.0):
            raise ValueError("edgewise_mass_per_length must be finite and >= 0 (kg/m), one value or one per "
                             "station of edgewise_span_m")
        if values.ndim == 1:
            if at is None:
                raise ValueError(
                    "edgewise_mass_per_length has several values but no edgewise_span_m: give the arc lengths "
                    "of the stations they belong to (values per element are not taken)"
                )
            span = np.array(at, dtype=np.float64)
            if span.shape != values.shape or span.size < 2:
                raise ValueError(f"edgewise_span_m must hold one station per value, at least two; got "
                                 f"{span.shape} for {values.shape}")
            if not np.all(np.isfinite(span)) or np.any(np.diff(span) <= 0.0):
                raise ValueError("edgewise_span_m must be finite and strictly increasing")
            span.setflags(write=False)
            object.__setattr__(self, "edgewise_span_m", span)
        elif at is not None:
            raise ValueError("edgewise_span_m goes with values per station; one value covers the whole beam")
        values.setflags(write=False)
        object.__setattr__(self, "edgewise_mass_per_length", values)

    @property
    def n_stations(self) -> int:
        return int(self.span_m.size)

    @property
    def has_pitch(self) -> bool:
        return self.pitch_kg_m2 is not None and bool(np.any(self.pitch_kg_m2))

    @property
    def has_edgewise(self) -> bool:
        return self.edgewise_mass_per_length is not None and bool(np.any(self.edgewise_mass_per_length))

    def edgewise_at(self, s: npt.ArrayLike) -> np.ndarray:
        """``m_e'`` (kg/m) at arc lengths ``s``: the one value, or linear between ``edgewise_span_m``."""
        s = np.asarray(s, dtype=np.float64)
        m_e = self.edgewise_mass_per_length
        if m_e is None:
            return np.zeros_like(s)
        if m_e.ndim == 0:
            return np.full_like(s, float(m_e))
        return np.interp(s, self.edgewise_span_m, m_e)

    def edge_direction(self, index: int, n_elements: int) -> np.ndarray:
        """The chord direction ``t`` of element ``index`` in its section axes."""
        tdir = None if self.chord_direction is None else _row(self.chord_direction, index, n_elements, "chord_direction")
        return _edge_direction_local(tdir, self.heave_local_axis)

    @property
    def formula(self) -> str:
        return MATRIX_FORMULA + (EDGEWISE_FORMULA if self.has_edgewise else "")

    @property
    def source(self) -> str:
        return MATRIX_SOURCE

    @property
    def pitch_note(self) -> str:
        return PITCH_MATRIX_WARNING if self.has_pitch else ""

    def placement(self, index: int, n_elements: int) -> Tuple[np.ndarray, np.ndarray]:
        """Heave direction ``n`` and mid-chord point ``r`` of element ``index`` in its section axes."""
        mid = _row(self.midchord, index, n_elements, "midchord")
        tdir = None if self.chord_direction is None else _row(self.chord_direction, index, n_elements, "chord_direction")
        return _heave_and_offset_local(mid, tdir, self.heave_local_axis)


def _pairs(value, name: str) -> np.ndarray:
    a = np.array(value, dtype=np.float64)
    if a.ndim == 1:
        a = np.array(_section_pair(a, name))
    elif a.ndim != 2 or a.shape[1] != 2 or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be one (X, Y) pair or (n_elem, 2) finite numbers; got shape {a.shape}")
    a.setflags(write=False)
    return a


def _row(a: np.ndarray, index: int, n_elements: int, name: str) -> np.ndarray:
    if a.ndim == 1:
        return a
    if a.shape[0] != n_elements:
        raise ValueError(f"{name} has {a.shape[0]} rows for {n_elements} elements")
    return a[index]


@dataclass
class AddedMassStation:
    """One station of the matrix model: where it lies and its rows on global DOFs.

    ``dofs`` are the global DOFs of its element; ``Phi_heave`` and ``Phi_pitch``
    their coefficients (rows of ``G_h`` and ``G_p``). ``direction`` and ``offset``
    are the heave axis and the mid-chord point from the beam axis, global.
    """

    index: int
    span_m: float
    element_id: int
    xi: float
    direction: npt.NDArray[np.float64]
    offset: npt.NDArray[np.float64]
    dofs: npt.NDArray[np.int64]
    Phi_heave: npt.NDArray[np.float64]
    Phi_pitch: npt.NDArray[np.float64]
    heave_kg_diagonal: float = 0.0


def beam_span_layout(coordinates: npt.ArrayLike, connectivity: Sequence) -> List[Tuple[int, float, float, bool]]:
    """Elements in order along the beam: ``(element index, s_start, s_end, reversed)``.

    The beam must be one unbranched chain that starts at the first node of the
    first element; ``s`` is arc length from there. ``reversed`` is true where the
    element's second node comes first along the span.
    """
    xyz = np.asarray(coordinates, dtype=np.float64)
    conn = [(int(a), int(b)) for a, b in (tuple(c)[:2] for c in connectivity)]
    if not conn:
        raise ValueError("the matrix added mass needs at least one element")
    at: Dict[int, List[int]] = {}
    for k, (a, b) in enumerate(conn):
        if a == b:
            raise ValueError(f"element {k} starts and ends at node {a}")
        at.setdefault(a, []).append(k)
        at.setdefault(b, []).append(k)
    if any(len(v) > 2 for v in at.values()):
        raise ValueError("the matrix added mass needs one unbranched chain of elements; a node joins three or more")
    node = conn[0][0]
    if len(at[node]) != 1:
        raise ValueError("span_m is measured from the first node of the first element, which must be an end of the beam")
    layout: List[Tuple[int, float, float, bool]] = []
    used = set()
    s = 0.0
    while True:
        nxt = [k for k in at[node] if k not in used]
        if not nxt:
            break
        k = nxt[0]
        used.add(k)
        a, b = conn[k]
        rev = node == b
        far = a if rev else b
        length = float(np.linalg.norm(xyz[b] - xyz[a]))
        layout.append((k, s, s + length, rev))
        s += length
        node = far
    if len(used) != len(conn):
        raise ValueError("the matrix added mass needs one connected chain of elements")
    return layout


TURNED_SECTION_DEG = 5.0


def _section_turn_deg(element) -> Optional[float]:
    """How far the section's mass principal axes are turned from the element's ``y`` and ``z``
    (degrees), or None where it can't be told (no section mass, or a round section)."""
    for name in ("section_analysis", "isotropic_section_analysis"):
        sa = getattr(element, name, None)
        mass_matrix = getattr(sa, "mass_matrix", None)
        if callable(mass_matrix):
            try:
                Ms = np.asarray(mass_matrix(), dtype=np.float64)
            except Exception:  # a section without a mass table
                continue
            if Ms.shape[0] < 6:
                continue
            i_yy, i_zz, i_yz = Ms[4, 4], Ms[5, 5], Ms[4, 5]
            if max(abs(i_yy - i_zz), 2.0 * abs(i_yz)) <= 1e-9 * max(abs(i_yy) + abs(i_zz), 1e-300):
                return None
            angle = 0.5 * np.degrees(np.arctan2(2.0 * abs(i_yz), abs(i_zz - i_yy)))
            return float(angle)
    return None


def _warn_turned_sections(elements, matrix: "AddedMassMatrix") -> None:
    """Warn where no chord_direction is given but the sections are turned in the element (bug EL-005).

    With the twist in the section tables and none in the element frames, the element's own
    axes are not the chord's, so heave and edgewise water act in the wrong directions. 1d-fem
    can't tell a twist from a section whose principal axes sit off its chord (camber, an
    offset spar), so it warns, above ``TURNED_SECTION_DEG``, rather than refuse.
    """
    if matrix.chord_direction is not None:
        return
    turned = [(e.element_id, a) for e in elements
              if (a := _section_turn_deg(e)) is not None and a > TURNED_SECTION_DEG]
    if turned:
        worst = max(turned, key=lambda p: p[1])
        warnings.warn(
            f"no chord_direction is given, so the added mass acts along the elements' own axes, but the "
            f"sections of {len(turned)} element(s) are turned in them by up to {worst[1]:.1f} degrees "
            f"(element {worst[0]}): if the twist is in the section tables, give chord_direction per element",
            UserWarning, stacklevel=4)


def _ends_along_span(op: _ElementRows, rev: bool, v_loc: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """``v_loc`` in global axes where the element starts and ends along the span."""
    first, last = op.Rt(0.0) @ v_loc, op.Rt(1.0) @ v_loc
    return (last, first) if rev else (first, last)


def _refuse_turnover(layout, rows_cache: Dict[int, "_ElementRows"], matrix: "AddedMassMatrix", elements) -> None:
    """Refuse a heave direction that turns over between neighbours, and a chord that does where a
    mid-chord offset along it is given (bug EL-004).

    One matrix couples every station, so heave measured one way in one element and the other
    way in the next cancels water instead of adding it. A flipped ``chord_direction`` or an
    element numbered backwards (its local ``y`` turns over) with ``heave_local_axis = y`` does it.
    """
    n_el = len(elements)
    prev = None
    for k, _, _, rev in layout:
        n_loc, r_loc = matrix.placement(k, n_el)
        t_loc = np.cross(n_loc, [1.0, 0.0, 0.0])  # the chord: n = e_x x t
        n_ends = _ends_along_span(rows_cache[k], rev, n_loc)
        t_ends = _ends_along_span(rows_cache[k], rev, t_loc)
        along = abs(float(r_loc @ t_loc)) > 0.0
        if prev is not None:
            kp, n_prev, t_prev, along_prev = prev
            a, b = elements[kp].element_id, elements[k].element_id
            if float(n_prev @ n_ends[0]) < 0.0:
                raise ValueError(
                    f"the heave direction turns over between elements {a} and {b} "
                    f"(n . n' = {float(n_prev @ n_ends[0]):.3g}): a chord_direction flipped between them, or an element "
                    "numbered backwards with heave_local_axis = y; one matrix needs one heave direction along the span"
                )
            if (along or along_prev) and float(t_prev @ t_ends[0]) < 0.0:
                raise ValueError(
                    f"the chord direction turns over between elements {a} and {b}, so the mid-chord offset along "
                    "the chord is measured opposite ways: an element numbered backwards, or a chord_direction "
                    "flipped; number the elements along the span"
                )
        prev = (k, n_ends[1], t_ends[1], along)


def added_mass_stations(
    elements: Sequence,
    coordinates: npt.ArrayLike,
    connectivity: Sequence,
    matrix: AddedMassMatrix,
) -> List[AddedMassStation]:
    """Each station's element, ``xi`` and heave and pitch rows on global DOFs."""
    elements = list(elements)
    xyz = np.asarray(coordinates, dtype=np.float64)
    conn = [tuple(int(v) for v in tuple(c)[:2]) for c in connectivity]
    if len(conn) != len(elements):
        raise ValueError(f"{len(conn)} connectivity rows for {len(elements)} elements")
    layout = beam_span_layout(xyz, conn)
    total = layout[-1][2]
    tol = SPAN_TOLERANCE * max(total, 1.0)
    span = matrix.span_m
    if span[0] < -tol or span[-1] > total + tol:
        raise ValueError(
            f"span_m runs from {span[0]:.9g} to {span[-1]:.9g} m, outside the beam's 0 to {total:.9g} m "
            "(arc length from the first node of the first element)"
        )
    rows_cache: Dict[int, _ElementRows] = {}
    for k, element in enumerate(elements):
        n0, n1 = conn[k]
        n_dof = int(np.asarray(element.assemble_global_dof_indices()).size)
        rows_cache[k] = _ElementRows(element, xyz[n0], xyz[n1], None, None, n_dof, what="the matrix added mass")
    _refuse_turnover(layout, rows_cache, matrix, elements)
    _warn_turned_sections(elements, matrix)
    starts = np.array([row[1] for row in layout])
    stations: List[AddedMassStation] = []
    for i, s in enumerate(span):
        s = float(min(max(s, 0.0), total))
        j = int(np.searchsorted(starts, s, side="right") - 1)
        j = min(max(j, 0), len(layout) - 1)
        k, s0, s1, rev = layout[j]
        length = s1 - s0
        d = s - s0
        if rev:
            d = length - d
        xi = float(np.clip(2.0 * d / length - 1.0, -1.0, 1.0))
        element = elements[k]
        dofs = np.asarray(element.assemble_global_dof_indices(), dtype=np.int64).ravel()
        n_loc, r_loc = matrix.placement(k, len(elements))
        direction, offset, Phi_h, Phi_p = rows_cache[k].rows(xi, n_loc, r_loc)
        stations.append(
            AddedMassStation(
                index=i,
                span_m=float(span[i]),
                element_id=int(element.element_id),
                xi=xi,
                direction=direction,
                offset=offset,
                dofs=dofs,
                Phi_heave=Phi_h,
                Phi_pitch=Phi_p,
                heave_kg_diagonal=float(matrix.heave_kg[i, i]),
            )
        )
    return stations


def edgewise_added_mass(
    elements: Sequence,
    coordinates: npt.ArrayLike,
    connectivity: Sequence,
    matrix: AddedMassMatrix,
    n_gauss: int = 4,
) -> List[Tuple[npt.NDArray[np.int64], npt.NDArray[np.float64]]]:
    """Each element's edgewise added mass on its global DOFs, ``(dofs, M_e)``; empty when none is given.

    ``M_e = sum_g Phi_e^T Phi_e m_e' w_g detJ``, with ``Phi_e = t^T N_u + (r x t)^T N_theta``
    the motion along the chord of the mid-chord point (module notes).
    """
    if not matrix.has_edgewise:
        return []
    elements = list(elements)
    xyz = np.asarray(coordinates, dtype=np.float64)
    conn = [tuple(int(v) for v in tuple(c)[:2]) for c in connectivity]
    layout = beam_span_layout(xyz, conn)
    total = layout[-1][2]
    if matrix.edgewise_span_m is not None:
        tol = SPAN_TOLERANCE * max(total, 1.0)
        at = matrix.edgewise_span_m
        if at[0] > tol or at[-1] < total - tol:
            raise ValueError(
                f"edgewise_span_m runs from {at[0]:.9g} to {at[-1]:.9g} m and must cover the beam, 0 to {total:.9g} m"
            )
    xg, wg = np.polynomial.legendre.leggauss(n_gauss)
    out = []
    for k, s0, s1, rev in layout:
        element = elements[k]
        length = s1 - s0
        along = 0.5 * (1.0 + xg) * length
        s_g = s1 - along if rev else s0 + along
        m_g = matrix.edgewise_at(s_g)
        if not np.any(m_g):
            continue
        dofs = np.asarray(element.assemble_global_dof_indices(), dtype=np.int64).ravel()
        n0, n1 = conn[k]
        op = _ElementRows(element, xyz[n0], xyz[n1], None, None, dofs.size, what="edgewise added mass")
        t_loc = matrix.edge_direction(k, len(elements))
        _, r_loc = matrix.placement(k, len(elements))
        M_e = np.zeros((dofs.size, dofs.size))
        for xi, w, m_e in zip(xg, wg, m_g):
            _, _, Phi_e, _ = op.rows(xi, t_loc, r_loc)
            M_e += w * 0.5 * op.L * m_e * np.outer(Phi_e, Phi_e)
        out.append((dofs, 0.5 * (M_e + M_e.T)))
    return out


def _given(value) -> bool:
    return value is not None


def added_mass_matrix_from_settings(simulation_settings: Dict[str, Any]) -> Optional[AddedMassMatrix]:
    """The ``[AddedMass]`` settings as one ``AddedMassMatrix``, or None unless ``model = matrix``.

    The matrices come from ``span_m``, ``heave_kg`` and ``pitch_kg_m2`` (arrays,
    from Python) or from ``matrix_file``, an ``.npz`` file holding arrays of those
    names (a relative path is read from the folder of the settings file). Strip
    coefficients with it, or matrix input without it, are refused (module notes).
    """
    cfg = (simulation_settings or {}).get("added_mass") or {}
    model = cfg.get("model")
    label = None if model is None else str(model).strip().lower()
    has_matrix = any(_given(cfg.get(key)) for key in MATRIX_KEYS)
    if label != MATRIX_MODEL:
        if any(_given(cfg.get(key)) for key in EDGEWISE_KEYS):
            raise ValueError(
                f"[AddedMass] edgewise_mass_per_length goes with model = {MATRIX_MODEL}, not with strips; "
                f"got model = {model!r}"
            )
        if has_matrix:
            raise ValueError(
                f"[AddedMass] span_m, heave_kg, pitch_kg_m2 and matrix_file go with model = {MATRIX_MODEL}; "
                f"got model = {model!r}"
            )
        return None
    strip = [key for key in STRIP_KEYS if _given(cfg.get(key))]
    if str(cfg.get("rotary_inertia", False)).strip().lower() == "true":
        strip.append("rotary_inertia")
    if strip:
        raise ValueError(
            f"[AddedMass] model = {MATRIX_MODEL} holds all the water, the strip's included; "
            f"remove {', '.join(strip)} so it is not counted twice"
        )
    arrays = {key: cfg.get(key) for key in ("span_m", "heave_kg", "pitch_kg_m2")}
    edge = {key: cfg.get(key) for key in EDGEWISE_KEYS}
    path = cfg.get("matrix_file")
    if path is not None:
        if any(v is not None for v in arrays.values()):
            raise ValueError("[AddedMass] give matrix_file or the arrays span_m, heave_kg, pitch_kg_m2, not both")
        path = os.fspath(path)
        if not os.path.isfile(path):
            raise FileNotFoundError(f"[AddedMass] matrix_file {path!r} not found")
        with np.load(path, allow_pickle=False) as data:
            unknown = sorted(set(data.files) - set(FILE_KEYS))
            if unknown:
                raise ValueError(
                    f"[AddedMass] matrix_file {path!r} holds {', '.join(unknown)}, which 1d-fem does not read; "
                    f"it reads {', '.join(FILE_KEYS)}"
                )
            missing = [key for key in ("span_m", "heave_kg") if key not in data.files]
            if missing:
                raise ValueError(f"[AddedMass] matrix_file {path!r} lacks {', '.join(missing)}")
            arrays = {key: (np.array(data[key]) if key in data.files else None)
                      for key in ("span_m", "heave_kg", "pitch_kg_m2")}
            in_file = {key: np.array(data[key]) for key in EDGEWISE_KEYS if key in data.files}
        if in_file:
            if any(v is not None for v in edge.values()):
                raise ValueError("[AddedMass] the edgewise added mass is in matrix_file and in the settings; give it once")
            edge = {key: in_file.get(key) for key in EDGEWISE_KEYS}
    if arrays["span_m"] is None or arrays["heave_kg"] is None:
        raise ValueError(f"[AddedMass] model = {MATRIX_MODEL} needs span_m and heave_kg, or matrix_file")
    return AddedMassMatrix(
        span_m=arrays["span_m"],
        heave_kg=arrays["heave_kg"],
        pitch_kg_m2=arrays["pitch_kg_m2"],
        midchord=(0.0, 0.0) if cfg.get("midchord") is None else cfg["midchord"],
        chord_direction=cfg.get("chord_direction"),
        heave_local_axis=str(cfg.get("heave_local_axis") or "z"),
        matrix_source=str(cfg.get("matrix_source") or (path or "")),
        edgewise_span_m=edge["edgewise_span_m"],
        edgewise_mass_per_length=edge["edgewise_mass_per_length"],
    )
