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
from dataclasses import dataclass, field, replace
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

    ``section`` names the walls (``SECTIONS``): the aluminium box, the same box with
    ``nu = 0`` (to separate the clamp's Poisson restraint) or a CFRP laminate.
    ``tip_kind`` is ``"traction"`` (the Saint-Venant traction, no tip end effect) or
    ``"rigid"`` (a rigid tip plate carrying the resultants as point loads, which also holds
    the tip section's warping, distortion and Poisson contraction).
    """

    name: str
    length: float
    n_along: int
    tip: Tuple[float, ...] = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    web_load: float = 0.0
    rib: Optional[float] = None
    stations: Tuple[float, ...] = ()
    title: str = ""
    section: str = "aluminium"
    tip_kind: str = "traction"
    edge_y: float = 0.12                       # y of the flange "edge" point compared (centre: y = 0)
    taper: float = 1.0                         # tip depth over root depth (``taper.py``)


CASES: Dict[str, Case] = {
    c.name: c for c in (
        Case("torque", 0.6, 48, tip=(0, 0, 0, 0, 0, 1000.0), stations=(1 / 96, 0.125), title="Tip torque, L = 2b"),
        Case("flap_shear", 0.6, 48, tip=(0, 0, 0, 0, 5000.0, 0), stations=(1 / 96, 0.125, 0.25, 0.5),
             title="Tip flapwise shear, L = 2b"),
        Case("web_load", 1.2, 96, web_load=-1.0e4, title="Eccentric web load, L = 4b, no rib"),
        Case("web_load_rib", 1.2, 96, web_load=-1.0e4, rib=0.5, title="Eccentric web load, L = 4b, rib at L/2"),
        Case("torque_rigid_tip", 0.6, 48, tip=(0, 0, 0, 0, 0, 1000.0), stations=(1 / 96, 0.125, 1 - 1 / 96),
             tip_kind="rigid", title="Tip torque through a rigid tip plate, L = 2b"),
        Case("flap_shear_rigid_tip", 0.6, 48, tip=(0, 0, 0, 0, 5000.0, 0), stations=(1 / 96, 0.125, 0.875, 1 - 1 / 96),
             tip_kind="rigid", title="Tip flapwise shear through a rigid tip plate, L = 2b"),
        Case("flap_shear_nu0", 0.6, 48, tip=(0, 0, 0, 0, 5000.0, 0), stations=(1 / 96, 0.125, 0.25, 0.5),
             section="aluminium_nu0", title="Tip flapwise shear, L = 2b, nu = 0"),
        Case("torque_cfrp", 0.6, 48, tip=(0, 0, 0, 0, 0, 1000.0), stations=(1 / 96, 0.125),
             section="cfrp", title="Tip torque, L = 2b, CFRP [45/-45/0]s walls"),
        Case("flap_shear_cfrp", 0.6, 48, tip=(0, 0, 0, 0, 5000.0, 0), stations=(1 / 96, 0.125, 0.25, 0.5),
             section="cfrp", title="Tip flapwise shear, L = 2b, CFRP [45/-45/0]s walls"),
        Case("torque_channel", 0.6, 48, tip=(0, 0, 0, 0, 0, 20.0), stations=(1 / 96, 0.125), section="channel",
             edge_y=0.04, title="Tip torque, open channel 0.1 x 0.12 m, L = 0.6 m"),
        Case("torque_tapered", 0.6, 48, tip=(0, 0, 0, 0, 0, 1000.0), stations=(1 / 96, 0.125), taper=0.5,
             title="Tip torque, box tapering to half its depth, L = 2b"),
        Case("flap_shear_tapered", 0.6, 48, tip=(0, 0, 0, 0, 5000.0, 0), stations=(1 / 96, 0.125, 0.25, 0.5),
             taper=0.5, title="Tip flapwise shear, box tapering to half its depth, L = 2b"),
        Case("torque_channel_rigid_tip", 0.6, 48, tip=(0, 0, 0, 0, 0, 20.0), stations=(1 / 96, 0.125),
             section="channel", tip_kind="rigid", edge_y=0.04,
             title="Tip torque through a rigid tip plate, open channel, L = 0.6 m"),
        Case("flap_shear_channel_rigid_tip", 0.6, 48, tip=(0, 0, 0, 0, 200.0, 0), stations=(1 / 96, 0.125, 0.25, 0.5),
             section="channel", tip_kind="rigid", edge_y=0.04,
             title="Tip flapwise shear through a rigid tip plate, open channel, L = 0.6 m"),
    )
}

#: wall materials and layups of the box (all walls alike, angles in each wall's own axes)
SECTIONS = ("aluminium", "aluminium_nu0", "cfrp", "channel")
#: the open channel: web at y = -CHANNEL_B / 2, flanges (walls 1 and 3) towards +y, 2 mm aluminium
CHANNEL_B = 0.1
CFRP_LAYUP = (45.0, -45.0, 0.0, 0.0, -45.0, 45.0)


def box_section(kind: str = "aluminium"):
    """The thin-walled ``SectionSpec`` of the box (``examples/_shared/thin_walled_jobs.py``)."""
    import thin_walled_jobs as common
    from tests.test_gbt_2d_sections import _box_section

    sec = _box_section()
    if kind == "aluminium":
        return sec
    if kind == "aluminium_nu0":
        return replace(sec, materials={1: common.Material(70e9, 70e9, 35e9, 0.0, 35e9, 35e9, 2700.0)})
    if kind == "channel":
        b, h = CHANNEL_B, DEPTH
        pts = {1: (b / 2, -h / 2), 2: (-b / 2, -h / 2), 3: (-b / 2, h / 2), 4: (b / 2, h / 2)}
        return replace(sec, points=pts, walls=[(1, 1, 2, 1), (2, 2, 3, 1), (3, 3, 4, 1)])
    if kind == "cfrp":
        mat = common.Material(135e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1550.0)
        t = THICK / len(CFRP_LAYUP)
        return replace(sec, materials={1: mat}, laminates={1: [(1, a, t) for a in CFRP_LAYUP]})
    raise ValueError(f"unknown section {kind!r}; known: {SECTIONS}")


_MESHES: Dict[str, object] = {}


def box_mesh(kind: str = "aluminium"):
    """The 2D section mesh of the box (ASM ``SectionMesh``): ``Q8``, 24 along each wall,
    mitred corners, one row per ply (``tests/test_gbt_2d_sections.box_mesh`` for aluminium)."""
    if kind not in _MESHES:
        import thin_walled_jobs as common
        from anisotropic_section_model.solid.mesh import SectionMesh

        tw = common.build_analysis(box_section(kind))
        _MESHES[kind] = SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=24)
    return _MESHES[kind]


@dataclass
class MidlinePoints:
    """Mid-thickness points of the 2D mesh: node pairs, coordinates and their wall and ``s``."""

    pairs: np.ndarray                 # (n, 2) 2D node indices (inner, outer); both are element corners
    yz: np.ndarray                    # (n, 2) mid-thickness coordinates
    wall: np.ndarray                  # (n,) wall id the point lies on
    s: np.ndarray                     # (n,) arc length from the wall's start
    corners: List[int] = field(default_factory=list)   # point index at each junction of two walls
    corner_yz: Optional[np.ndarray] = None             # (k, 2) junction coordinates, in that order
    closed: bool = True                                # the walls close a single cell
    walls: List[tuple] = field(default_factory=list)   # (wall_id, start yz, end yz) of the section


def _midline_distance(yz: np.ndarray, section) -> np.ndarray:
    """Distance of points ``yz`` (n, 2) from the nearest wall midline segment."""
    d = np.full(len(yz), np.inf)
    for _, a, b, _ in section.walls:
        pa, pb = np.array(section.points[a]), np.array(section.points[b])
        t = pb - pa
        s = np.clip((yz - pa) @ t / (t @ t), 0.0, 1.0)
        d = np.minimum(d, np.linalg.norm(pa + s[:, None] * t - yz, axis=1))
    return d


def midline_points(mesh, section) -> MidlinePoints:
    """Mid-thickness points of the walls.

    With one row of ``Q8`` elements through the wall (the aluminium box) they are the
    through-thickness corner-node pairs of each row (edges ``0-3`` and ``1-2``), each point
    the mean of its pair. With several rows (a laminate of an even number of equal plies) a
    row interface lies on the midline, and its nodes are the points (a pair ``(i, i)``)."""
    corner_nodes = np.unique(np.concatenate([np.asarray(c[:4]) for c in mesh.elements]))
    on_mid = corner_nodes[_midline_distance(mesh.nodes[corner_nodes], section) < 1e-9]
    pairs = set()
    if on_mid.size == 0:
        for conn in mesh.elements:
            pairs.add(tuple(sorted((int(conn[0]), int(conn[3])))))
            pairs.add(tuple(sorted((int(conn[1]), int(conn[2])))))
    else:
        pairs = {(int(i), int(i)) for i in on_mid}      # element corners: the prism has them on every layer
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
    count: Dict[int, int] = {}
    for _, a, b, _ in section.walls:
        count[a] = count.get(a, 0) + 1
        count[b] = count.get(b, 0) + 1
    junction_ids = [p for _, a, _, _ in section.walls for p in (a,) if count[p] == 2]
    if not junction_ids or len(junction_ids) < sum(1 for v in count.values() if v == 2):
        junction_ids = [p for p, v in count.items() if v == 2]
    cyz = np.array([pts[p] for p in junction_ids], dtype=float)
    corners = [int(np.argmin(np.linalg.norm(yz - c, axis=1))) for c in cyz]
    off = [float(np.linalg.norm(yz[i] - c)) for i, c in zip(corners, cyz)]
    if max(off) > 1e-9:
        raise ValueError(f"no mid-thickness point at a wall junction (off by {max(off):.2e} m)")
    closed = all(v == 2 for v in count.values())
    wl = [(wid, np.array(pts[a], dtype=float), np.array(pts[b], dtype=float)) for wid, a, b, _ in section.walls]
    return MidlinePoints(pairs_arr, yz, np.array(walls), np.array(ss), corners, cyz, closed, wl)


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
        # per wall: its points in order of s, and their trapezoid weights
        self.wall_rot = {}
        self.circ = np.zeros((n, 2))
        area = 0.0
        for wid, a, b in pts.walls:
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
            # the wall's in-plane rotation: slope of its normal displacement u_n along s
            # (n = t turned +90 degrees, so a rigid rotation gives every wall the same slope)
            nrm = np.array([-t[1], t[0]])
            sc = s - s.mean()
            row = np.zeros((n, 2))
            for i, si in zip(on, sc):
                row[i] = si / float(sc @ sc) * nrm
            self.wall_rot[wid] = row
        if pts.closed:
            # circulation twist: theta = (1 / 2 A_c) * closed integral of u_s ds, the rotation
            # that does work with a uniform (Bredt) shear flow
            self.circ /= 2.0 * area
        else:
            self.circ = None                           # open: the twist is the rigid fit
        # axial plane fit: u_x = u0 + theta_y zc - theta_z yc
        P = np.column_stack([np.ones(n), zc, -yc])
        self.plane = np.linalg.pinv(P)                 # (3, n) on u_x
        self.residual = np.eye(n) - P @ self.plane
        om = self.residual @ omega
        self.omega = om
        self.warp = om / float(om @ om)                # (n,) on u_x
        self.diagonals = []
        c, cyz = pts.corners, pts.corner_yz
        if pts.closed and len(c) == 4:
            for i, j in ((0, 2), (1, 3)):
                d = cyz[j] - cyz[i]
                self.diagonals.append((c[i], c[j], d / np.linalg.norm(d)))
        # open: flanges (walls with a free end) against the wall between the junctions (web)
        ends: Dict[tuple, int] = {}
        for wid, a, b in pts.walls:
            for q in (a, b):
                ends[tuple(np.round(q, 12))] = ends.get(tuple(np.round(q, 12)), 0) + 1
        self.web = [wid for wid, a, b in pts.walls if ends[tuple(np.round(a, 12))] == 2 and ends[tuple(np.round(b, 12))] == 2]
        self.flanges = [wid for wid, a, b in pts.walls if wid not in self.web]

    def evaluate(self, U: np.ndarray) -> Dict[str, float]:
        """Span quantities of one state ``U`` (n_points, 3)."""
        U = np.asarray(U, dtype=np.float64)
        v0, w0, th_fit = self.inplane @ np.concatenate([U[:, 1], U[:, 2]])
        theta = float(np.sum(self.circ * U[:, 1:])) if self.circ is not None else float(th_fit)
        u0, thy, thz = self.plane @ U[:, 0]
        psi = float(self.warp @ (self.residual @ U[:, 0]))
        if self.diagonals:
            ext = [float((U[j, 1:] - U[i, 1:]) @ d) for i, j, d in self.diagonals]
            chi = 0.5 * (ext[0] - ext[1])
        elif len(self.web) == 1 and len(self.flanges) == 2:
            # open: the mean rotation of the two flanges relative to the web (both flanges
            # swinging the same way about their corners, the distortion torsion drives in a channel)
            rot = {wid: float(np.sum(r * U[:, 1:])) for wid, r in self.wall_rot.items()}
            f1, f2 = self.flanges
            chi = 0.5 * ((rot[f2] - rot[self.web[0]]) + (rot[f1] - rot[self.web[0]]))
        else:
            chi = 0.0
        return {"theta": theta, "theta_fit": float(th_fit), "v": float(v0), "w": float(w0), "u": float(u0),
                "theta_y": float(thy), "theta_z": float(thz), "psi": psi, "chi": chi}


def torsional_warping(mesh, pts: MidlinePoints) -> np.ndarray:
    """Saint-Venant torsional warping per unit twist rate at the points, from ASM's 2D
    analysis of the same mesh (mean of the pair's two nodes)."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    omega = SolidSectionAnalysis(mesh).warping_function()
    return omega[pts.pairs].mean(axis=1)
