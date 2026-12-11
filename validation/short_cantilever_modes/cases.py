"""Short cantilever cases for the section-mode checks, and the span quantities they compare.

All cases use the thin aluminium box of ``tests/test_gbt_2d_sections.py`` (0.3 m wide in
``y``, 0.12 m deep in ``z``, 2 mm walls, wall 1 the bottom flange, 2 the right web, 3 the
top flange, 4 the left web). Its 2D section mesh (``Q8``, 24 elements along each wall,
mitred corners) is what the ``C3D20R`` reference is extruded from, so the solid, the 2D
GBT and the thin-walled GBT all describe the same section.

The span quantities are linear functionals of the displacement at a fixed set of midline
points, the mid-thickness points of the section mesh (each the mean of an inner and an
outer node). The solid and every beam are measured with the same functionals:

- **twist** ``theta(x)``: the circulation of the in-plane displacement round the midline
  over twice the enclosed area, ``(1 / 2A) closed-integral u_s ds``, the rotation that does
  work with a Bredt shear flow (a rigid rotation gives it exactly; the box distortion mode
  adds nothing). The least-squares rigid rotation is kept as ``theta_fit``;
- **warping** ``psi(x)``: the axial displacement less its plane fit, projected on the
  Saint-Venant torsional warping ``omega`` of the thin-walled section (``psi = theta'``
  where the section warps freely);
- **distortion** ``chi(x)``: half the difference of the elongations of the two midline
  diagonals of the box, ``(d_13 - d_24) / 2``, from the corner points.

Flange shear lag is compared on the axial stress ``sigma_xx`` across the top flange
(wall 3) at stations near the root.
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
for _p in (REPO, os.path.join(REPO, "examples", "_shared")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

WIDTH, DEPTH, THICK = 0.3, 0.12, 2e-3
CORNERS = np.array([(-WIDTH / 2, -DEPTH / 2), (WIDTH / 2, -DEPTH / 2), (WIDTH / 2, DEPTH / 2),
                    (-WIDTH / 2, DEPTH / 2)])
TOP_FLANGE, RIGHT_WEB = 3, 2


@dataclass(frozen=True)
class Case:
    """A clamped box cantilever.

    ``tip`` is the tip load in ASM's ``FORCES`` order ``[N, M_y, M_z, V_y, V_z, T]``,
    applied in the solid as the Saint-Venant traction of those forces (so the tip itself
    adds no end effect). ``web_load`` is a uniform vertical surface load (N/m^2) on the
    right web over the whole span, which bends, twists and distorts the box. ``rib`` is
    the fraction of the span at which a rigid in-plane diaphragm sits (``None``: no rib).
    ``stations`` are the fractions of the span where the flange stress is compared.
    """

    name: str
    length: float
    n_along: int
    tip: Tuple[float, ...] = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    web_load: float = 0.0
    rib: Optional[float] = None
    stations: Tuple[float, ...] = ()
    title: str = ""


CASES: Dict[str, Case] = {
    c.name: c for c in (
        Case("torque", 0.6, 48, tip=(0, 0, 0, 0, 0, 1000.0), stations=(1 / 96, 0.125), title="Tip torque, L = 2b"),
        Case("flap_shear", 0.6, 48, tip=(0, 0, 0, 0, 5000.0, 0), stations=(1 / 96, 0.125, 0.25, 0.5),
             title="Tip flapwise shear, L = 2b"),
        Case("web_load", 1.2, 96, web_load=-1.0e4, title="Eccentric web load, L = 4b, no rib"),
        Case("web_load_rib", 1.2, 96, web_load=-1.0e4, rib=0.5, title="Eccentric web load, L = 4b, rib at L/2"),
    )
}


def box_mesh():
    """The 2D section mesh of the box (ASM ``SectionMesh``)."""
    from tests.test_gbt_2d_sections import box_mesh as mesh

    return mesh()


def box_section():
    """The thin-walled ``SectionSpec`` of the box (``examples/_shared/thin_walled_jobs.py``)."""
    from tests.test_gbt_2d_sections import _box_section

    return _box_section()


@dataclass
class MidlinePoints:
    """Mid-thickness points of the 2D mesh: node pairs, coordinates and their wall and ``s``."""

    pairs: np.ndarray                 # (n, 2) 2D node indices (inner, outer); both are element corners
    yz: np.ndarray                    # (n, 2) mid-thickness coordinates
    wall: np.ndarray                  # (n,) wall id the point lies on
    s: np.ndarray                     # (n,) arc length from the wall's start
    corners: List[int] = field(default_factory=list)   # point index of each box corner (CORNERS order)


def midline_points(mesh, section) -> MidlinePoints:
    """Through-thickness corner-node pairs of the ``Q8`` rows (edges ``0-3`` and ``1-2``)."""
    pairs = set()
    for conn in mesh.elements:
        pairs.add(tuple(sorted((int(conn[0]), int(conn[3])))))
        pairs.add(tuple(sorted((int(conn[1]), int(conn[2])))))
    pairs_arr = np.array(sorted(pairs))
    yz = mesh.nodes[pairs_arr].mean(axis=1)
    pts = section.points
    walls, ss = [], []
    for y, z in yz:
        best = None
        for wid, a, b, _ in section.walls:
            pa, pb = np.array(pts[a]), np.array(pts[b])
            t = pb - pa
            L = float(np.linalg.norm(t))
            s = float(np.clip((np.array([y, z]) - pa) @ t / L, 0.0, L))
            d = float(np.linalg.norm(pa + s * t / L - (y, z)))
            if best is None or d < best[0] - 1e-12:
                best = (d, wid, s)
        walls.append(best[1])
        ss.append(best[2])
    corners = [int(np.argmin(np.linalg.norm(yz - c, axis=1))) for c in CORNERS]
    off = [float(np.linalg.norm(yz[i] - c)) for i, c in zip(corners, CORNERS)]
    if max(off) > 1e-9:
        raise ValueError(f"no mid-thickness point at a box corner (off by {max(off):.2e} m)")
    return MidlinePoints(pairs_arr, yz, np.array(walls), np.array(ss), corners)


def _cross(a, b) -> float:
    return float(a[0] * b[1] - a[1] * b[0])


class Functionals:
    """The span quantities as row vectors acting on the stacked displacements of the points.

    A state is ``(n_points, 3)`` displacements ``[u_x, u_y, u_z]`` at the midline points.
    """

    def __init__(self, pts: MidlinePoints, omega: np.ndarray, section=None):
        self.pts = pts
        y, z = pts.yz[:, 0], pts.yz[:, 1]
        n = y.size
        self.centre = np.array([y.mean(), z.mean()])
        yc, zc = y - self.centre[0], z - self.centre[1]
        # in-plane rigid fit: [v0, w0, theta] from u_y = v0 - theta zc, u_z = w0 + theta yc
        A = np.zeros((2 * n, 3))
        A[:n, 0], A[:n, 2] = 1.0, -zc
        A[n:, 1], A[n:, 2] = 1.0, yc
        self.inplane = np.linalg.pinv(A)              # (3, 2n) on [u_y; u_z]
        # circulation twist: theta = (1 / 2 A_c) * closed integral of u_s ds (trapezoid along
        # each wall), the rotation that does work with a uniform (Bredt) shear flow
        self.circ = np.zeros((n, 2))
        area = 0.0
        for k in range(4):
            a, b = CORNERS[k], CORNERS[(k + 1) % 4]
            t = (b - a) / np.linalg.norm(b - a)
            on = [i for i in range(n) if abs(_cross(t, pts.yz[i] - a)) < 1e-9
                  and -1e-9 <= (pts.yz[i] - a) @ t <= np.linalg.norm(b - a) + 1e-9]
            on.sort(key=lambda i: (pts.yz[i] - a) @ t)
            s = np.array([(pts.yz[i] - a) @ t for i in on])
            w = np.zeros(len(on))
            w[:-1] += 0.5 * np.diff(s)
            w[1:] += 0.5 * np.diff(s)
            for i, wi in zip(on, w):
                self.circ[i] += wi * t
            area += 0.5 * _cross(a, b)
        self.circ /= 2.0 * area
        # axial plane fit: u_x = u0 + theta_y zc - theta_z yc
        P = np.column_stack([np.ones(n), zc, -yc])
        self.plane = np.linalg.pinv(P)                 # (3, n) on u_x
        self.residual = np.eye(n) - P @ self.plane
        om = self.residual @ omega
        self.omega = om
        self.warp = om / float(om @ om)                # (n,) on u_x
        self.diagonals = []
        c = pts.corners
        for i, j in ((0, 2), (1, 3)):
            d = CORNERS[j] - CORNERS[i]
            self.diagonals.append((c[i], c[j], d / np.linalg.norm(d)))

    def evaluate(self, U: np.ndarray) -> Dict[str, float]:
        """Span quantities of one state ``U`` (n_points, 3)."""
        U = np.asarray(U, dtype=np.float64)
        v0, w0, th_fit = self.inplane @ np.concatenate([U[:, 1], U[:, 2]])
        theta = float(np.sum(self.circ * U[:, 1:]))
        u0, thy, thz = self.plane @ U[:, 0]
        psi = float(self.warp @ (self.residual @ U[:, 0]))
        ext = [float((U[j, 1:] - U[i, 1:]) @ d) for i, j, d in self.diagonals]
        return {"theta": theta, "theta_fit": float(th_fit), "v": float(v0), "w": float(w0), "u": float(u0),
                "theta_y": float(thy), "theta_z": float(thz), "psi": psi, "chi": 0.5 * (ext[0] - ext[1])}


def torsional_warping(mesh, pts: MidlinePoints) -> np.ndarray:
    """Saint-Venant torsional warping per unit twist rate at the points, from ASM's 2D
    analysis of the same mesh (mean of the pair's two nodes)."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    omega = SolidSectionAnalysis(mesh).warping_function()
    return omega[pts.pairs].mean(axis=1)
