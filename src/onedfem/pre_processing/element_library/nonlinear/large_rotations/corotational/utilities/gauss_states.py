# pre_processing/element_library/nonlinear/large_rotations/corotational/utilities/gauss_states.py
"""Strains, section forces and energy at the Gauss points of a corotational beam (bug PP-007).

The local deformation ``p`` (rigid motion taken out) goes through the core's own ``B``. That is
not enough for the axial force: a chord bent by a small local slope ``v'`` is longer than its
ends say, ``eps = u' + v'^2 / 2``, and on a slender beam ``EA v'^2 / 2`` is of the size of the
load. So the quadratic strains the element's energy works with are added. With
``g = [v', w', phi', phi]`` and ``S`` the second-order section matrix, linear in the section
forces ``F`` (``second_order.geometric_section_matrix``, ``c = H F``)::

    1/2 g^T S(H F) g = F . q,    q_i = 1/2 g^T S(H e_i) g

``q`` is averaged over the element, as the chord's stretch sees it. What a plane section cannot
take of the fibres' quadratic strain, and the pull of the stressed fibres on the twisted section
(Wagner), adds ``W phi'`` to the torque.

The shear forces of a beam with a shear strain per direction come from the element's own nodal
force, turned to the section's axes. ``G A gamma`` alone misses about ``M phi' / 2`` in a beam
that bends and twists: the core pairs its shear strain with moments along the chord's axes.
Third-order beams keep theirs, whose shear row is not the whole shear force.
"""

from __future__ import annotations

from typing import Any, List, Tuple

import numpy as np

from onedfem.pre_processing.element_library.framed_element import _T, local_state
from .rotation import rotation_exp

_X, _W = np.polynomial.legendre.leggauss(4)


def _state(el: Any, U_e: np.ndarray, xi: float) -> Tuple[Any, np.ndarray, np.ndarray]:
    """``(core, g, c)`` at ``xi``: the element (or its arc's sub-element) and its second-order state."""
    core, u, x = local_state(el, U_e, xi)
    G, c = core._geometric_state(x, u)
    return core, G @ u, c


def _section_axes(el: Any, U_e: np.ndarray, p: np.ndarray, U: np.ndarray, xi: float) -> np.ndarray:
    """The turned section's axes at ``xi`` (columns, global)."""
    turned = rotation_exp(U_e[3:6]) @ el._E0 @ rotation_exp(p[3:6]).T         # the frame on the chord
    u, x = p, xi
    if getattr(el, "_cr_chord_R", None) is not None:
        chain = el._frame_chain
        t = 0.5 * (xi + 1.0) * chain.m
        i = min(int(t), chain.m - 1)
        turned = turned @ el._E0.T @ chain.frames[i]
        u, x = chain.sub_displacements(U)[i], 2.0 * (t - i) - 1.0
    return turned @ rotation_exp(0.5 * (1.0 - x) * u[3:6] + 0.5 * (1.0 + x) * u[9:12])


def gauss_states(el: Any, U_e: np.ndarray, gauss_data: List[Any]) -> List[Tuple[np.ndarray, np.ndarray, float]]:
    """``(strain, stress, energy per length)`` at each cached Gauss point, in the section's own axes."""
    from onedfem.pre_processing.element_library.linear import geometric_section_matrix

    U_e = np.asarray(U_e, dtype=np.float64).ravel()
    p = el.local_deformation(U_e)
    # the cached operators act on displacements in global axes: p as such, about the element at rest
    if getattr(el, "_cr_chord_R", None) is not None:
        U, panels = el._cr_Ti @ p, int(el._frame_chain.m)
    elif getattr(el, "_frame_mesh", False):
        U, panels = np.linalg.solve(_T(el, p.size), p), 1
    else:
        U, panels = p, 1

    q, fibres = np.zeros(6), None
    # stresses of the core's own warping strains (rows 6 on) that work on the quadratic strains too
    X = el._warping_geometric_terms()
    warping = np.zeros(0 if X is None else X.shape[1])
    pts = el._axial_pts
    H = el._geometric_terms_matrix() @ el._element_force_order
    for i in range(panels):
        for x, w in zip(_X, _W):
            _, g, _ = _state(el, U_e, -1.0 + (2 * i + 1 + x) / panels)
            q += 0.5 * w / panels * np.array([0.5 * g @ geometric_section_matrix(h) @ g for h in H.T])
            if X is not None:
                warping += 0.5 * w / panels * np.array([0.5 * g @ geometric_section_matrix(h) @ g for h in X.T])
            if pts is not None:
                e2 = 0.5 * ((g[0] - pts[:, 1] * g[2]) ** 2 + (g[1] + pts[:, 0] * g[2]) ** 2)
                fibres = (0.0 if fibres is None else fibres) + 0.5 * w / panels * e2
    r2 = rest = None
    if fibres is not None:
        plane = np.column_stack([np.ones(len(pts)), pts[:, :2]])
        root = np.sqrt(np.abs(pts[:, 2]))[:, None]
        rest = fibres - plane @ np.linalg.lstsq(root * plane, root[:, 0] * fibres, rcond=None)[0]
        r2 = pts[:, 0] ** 2 + pts[:, 1] ** 2

    end_force = None if el._shear_rows is None else el.internal_force_vector(U_e)[6:9]
    thermal = getattr(el, "thermal_load", None) is not None
    out = []
    for gp in gauss_data:
        strain = gp.B_matrix @ U
        carried = np.any(gp.B_matrix[:6] != 0.0, axis=1)      # a shear-rigid beam has no shear strain
        extra = np.zeros(strain.size)
        extra[:6] = np.where(carried, q, 0.0)
        strain = strain + extra
        elastic = strain - el.thermal_strain(strain.size) if thermal else strain
        stress = gp.D_matrix @ elastic
        energy = 0.5 * float(elastic @ stress)
        if X is not None:
            more = warping - gp.D_matrix[6:, :6] @ extra[:6]
            energy += float(more @ elastic[6:])
            stress[6:] += more
        _, g, c = _state(el, U_e, float(gp.xi))
        c = c + H @ (gp.D_matrix @ extra)[:6]
        wagner = c[3]
        if rest is not None:
            wagner += float((pts[:, 2] * rest) @ r2)
            energy += 0.5 * float((pts[:, 2] * rest) @ rest)
        stress[el._torque_row] += wagner * g[2]
        if el._shear_rows is not None and carried[el._shear_rows].all():
            stress[el._shear_rows] = (_section_axes(el, U_e, p, U, float(gp.xi)).T @ end_force)[1:]
        dF, dE = el._extra_section_state(float(gp.xi), p, strain.size)
        out.append((strain, stress + dF, energy + dE))
    return out
