"""A solid quadrilateral section and its operators for the section-field beam tests, assembled here so the
tests need no section provider: 8-node elements, 3 x 3 Gauss points, isotropic or orthotropic material."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np

from onedfem.pre_processing.element_library.linear.beam.fosdt.section_field import SectionOperators

_CO = np.array([(-1, -1), (1, -1), (1, 1), (-1, 1), (0, -1), (1, 0), (0, 1), (-1, 0)], float)


def _q8(a: float, b: float):
    N, D = np.zeros(8), np.zeros((2, 8))
    for i, (p, q) in enumerate(_CO):
        if i < 4:
            N[i] = (1 + p * a) * (1 + q * b) * (p * a + q * b - 1) / 4
            D[:, i] = p * (1 + q * b) * (2 * p * a + q * b) / 4, q * (1 + p * a) * (p * a + 2 * q * b) / 4
        elif p == 0:
            N[i], D[:, i] = (1 - a * a) * (1 + q * b) / 2, (-a * (1 + q * b), q * (1 - a * a) / 2)
        else:
            N[i], D[:, i] = (1 + p * a) * (1 - b * b) / 2, (p * (1 - b * b) / 2, -b * (1 + p * a))
    return N, D


def isotropic(E: float = 70e9, nu: float = 0.3) -> np.ndarray:
    lam, G = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    C = np.diag([2 * G] * 3 + [G] * 3)
    C[:3, :3] += lam
    return C                                                 # xx, yy, zz, yz, xz, xy


def grid(n: int = 2):
    """Unit-square lattice points and cells of ``n x n`` 8-node elements."""
    key, pts, cells = {}, [], []
    for i in range(n):
        for j in range(n):
            conn = []
            for a, b in _CO:
                p = (2 * i + 1 + int(a), 2 * j + 1 + int(b))
                if p not in key:
                    key[p] = len(pts)
                    pts.append((p[0] / (2 * n) - 0.5, p[1] / (2 * n) - 0.5))
                conn.append(key[p])
            cells.append(conn)
    return np.array(pts), np.array(cells)


def section_nodes(x: float, taper: bool = True, n: int = 2) -> np.ndarray:
    """Node positions at ``x``: a rectangle 0.3 by 0.2 whose sides shrink and shift at different rates,
    quadratically in ``x``, so the stations between two ends are not on straight lines."""
    p, _ = grid(n)
    s = x if taper else 0.0
    b, h = 0.3 - 0.06 * s - 0.01 * s * s, 0.2 - 0.02 * s
    return np.column_stack([p[:, 0] * b + 0.02 * s * s + 0.05 * s * p[:, 1], p[:, 1] * h * (1 + 0.1 * s * p[:, 0])])


def rigid(y: np.ndarray) -> np.ndarray:
    """``[u, v, w, theta_x, theta_y, theta_z]`` on the nodes ``y`` (n, 2)."""
    P = np.zeros((3 * len(y), 6))
    P[0::3, 0] = P[1::3, 1] = P[2::3, 2] = 1.0
    P[1::3, 3], P[2::3, 3] = -y[:, 1], y[:, 0]
    P[0::3, 4], P[0::3, 5] = y[:, 1], -y[:, 0]
    return P


def operators(y: np.ndarray, rate: np.ndarray, cells: np.ndarray, C: np.ndarray, rho: float = 2700.0):
    """The station on nodes ``y`` whose material points move at ``rate`` along the beam; also the area load vector."""
    N3 = 3 * len(y)
    out = {k: np.zeros((N3, N3)) for k in ("xx", "xs", "ss", "mass")}
    area = np.zeros(len(y))
    g, w = np.polynomial.legendre.leggauss(3)
    for conn in cells:
        dof = (3 * conn[:, None] + np.arange(3)).ravel()
        for a, wa in zip(g, w):
            for b, wb in zip(g, w):
                N, D = _q8(a, b)
                J = D @ y[conn]
                dN, dA = np.linalg.solve(J, D), np.linalg.det(J) * wa * wb
                drift = (N @ rate[conn]) @ dN
                B, X = np.zeros((6, 24)), np.zeros((6, 24))
                B[1, 1::3], B[2, 2::3], B[3, 1::3], B[3, 2::3] = dN[0], dN[1], dN[1], dN[0]
                B[5, 0::3], B[4, 0::3] = dN[0], dN[1]
                for row, c in ((0, 0), (5, 1), (4, 2)):       # d/dx at a fixed place: the rate less the drift
                    B[row, c::3] -= drift
                    X[row, c::3] = N
                ix = np.ix_(dof, dof)
                out["xx"][ix] += dA * X.T @ C @ X
                out["xs"][ix] += dA * X.T @ C @ B
                out["ss"][ix] += dA * B.T @ C @ B
                out["mass"][ix] += dA * rho * np.kron(np.outer(N, N), np.eye(3))
                area[conn] += dA * N
    return SectionOperators(**out), area


def strains(y: np.ndarray, cells: np.ndarray) -> np.ndarray:
    """(6p, N): the strain the section's own motion gives at its points, on nodes ``y``, without a drift."""
    out, (g, _) = [], np.polynomial.legendre.leggauss(3)
    for conn in cells:
        for a in g:
            for b in g:
                D = _q8(a, b)[1]
                dN, B = np.linalg.solve(D @ y[conn], D), np.zeros((6, 3 * len(y)))
                B[1, 3 * conn + 1], B[2, 3 * conn + 2] = dN
                B[3, 3 * conn + 1], B[3, 3 * conn + 2] = dN[1], dN[0]
                B[5, 3 * conn], B[4, 3 * conn] = dN
                out.append(B)
    return np.vstack(out)


def point_stiffness(y: np.ndarray, cells: np.ndarray, C: np.ndarray) -> np.ndarray:
    """(6p, 6p): the material stiffness of the points of ``strains`` times their share of the area."""
    g, w = np.polynomial.legendre.leggauss(3)
    area = [np.linalg.det(_q8(a, b)[1] @ y[conn]) * wa * wb for conn in cells for a, wa in zip(g, w) for b, wb in zip(g, w)]
    return np.kron(np.diag(area), C)


def tube(flat: float, wall: float = 0.004, n: int = 12):
    """Nodes and cells of a thin closed tube, 0.3 wide and ``flat`` times as deep, one element through the wall."""
    k = np.arange(2 * n) * np.pi / n
    mid = 0.15 * np.column_stack([np.cos(k), flat * np.sin(k)])
    out = np.column_stack([flat * np.cos(k), np.sin(k)])
    out *= wall / 2 / np.linalg.norm(out, axis=1)[:, None]
    i = 2 * np.arange(n)
    j, o, m = (i + 2) % (2 * n), 2 * n, 4 * n + np.arange(n)
    cells = np.column_stack([i, i + o, j + o, j, m, i + 1 + o, np.roll(m, -1), i + 1])
    return np.vstack([mid - out, mid + out, mid[::2]]), cells


def member(L: float, n_el: int, taper: bool = True, n: int = 2, C=None):
    """Per element the consistent station (nodes at the ends' mean, rates their difference), and the nodes' positions;
    ``strains`` per node and ``points`` per element, for ``transfer_fields``."""
    _, cells = grid(n)
    C = isotropic() if C is None else C
    ys = [section_nodes(L * i / n_el, taper, n) for i in range(n_el + 1)]
    st = [operators((a + b) / 2, (b - a) * n_el / L, cells, C) for a, b in zip(ys, ys[1:])]
    return SimpleNamespace(stations=[s[0] for s in st], area=[s[1] for s in st], nodes=ys, cells=cells, C=C, L=L,
                           strains=[strains(y, cells) for y in ys],
                           points=[point_stiffness((a + b) / 2, cells, C) for a, b in zip(ys, ys[1:])])
