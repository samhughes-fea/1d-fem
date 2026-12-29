"""``transfer_fields``: a node's section fields from a loaded piece of the member (docs/r/R26)."""

from __future__ import annotations

import importlib

import numpy as np
import pytest

from onedfem.pre_processing.element_library.linear.beam.fosdt.section_field import SectionSpan, transfer_fields

from section_field_sections import isotropic, member, operators, point_stiffness, rigid, strains, tube

transfer = importlib.import_module(transfer_fields.__module__)
N_EL, LENGTH = 24, 2.4
TIP = np.array([1e4, 1e3, 2e3, 300.0, 150.0, -80.0])


def _orthotropic():
    """Stiff along the member and turned in its own plane, so stretching and twist are coupled."""
    S = np.zeros((6, 6))
    E1, E2, nu, G = 60e9, 9e9, 0.3, 5e9
    S[:3, :3] = [[1 / E1, -nu / E1, -nu / E1], [-nu / E1, 1 / E2, -nu / E2], [-nu / E1, -nu / E2, 1 / E2]]
    S[3:, 3:] = np.diag([1 / 3.4e9, 1 / G, 1 / G])
    c, s = np.cos(np.radians(25.0)), np.sin(np.radians(25.0))
    R = np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])
    pairs = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    T = np.array([[(1 if a < 3 else 2) * (R[i, k] * R[j, l] if k == l else
                                          0.5 * (R[i, k] * R[j, l] + R[i, l] * R[j, k])) for k, l in pairs]
                  for a, (i, j) in enumerate(pairs)])
    return T.T @ np.linalg.inv(S) @ T


@pytest.fixture(scope="module")
def beam():
    m = member(LENGTH, N_EL, C=_orthotropic())
    m.P = [rigid(y) for y in m.nodes]
    m.h = [LENGTH / N_EL] * N_EL
    return m


def _solve(m, fields, tip=None, line=None, end=None):
    """Clamped at the first node; ``fields`` of the others. Returns the nodal displacements and the loads' work."""
    n = [0] + [f.shape[1] for f in fields[1:]]
    at = np.cumsum([0, *n])
    K, F = np.zeros((at[-1],) * 2), np.zeros(at[-1])
    Z = [np.zeros((len(m.P[0]), 0)), *fields[1:]]
    for e, s in enumerate(m.stations):
        a, b, h, ix = Z[e], Z[e + 1], m.h[e], slice(at[e], at[e + 2])
        K[ix, ix] += h * s.energy(np.hstack([-a, b]) / h, np.hstack([a, b]) / 2)
        if line is not None:
            F[ix] += h * np.hstack([a, b]).T @ line[e] / 2
    if tip is not None:
        F[at[-2]:at[-2] + 6] += tip
    if end is not None:
        F[at[-2]:] += Z[-1].T @ end
    s = 1.0 / np.sqrt(np.diag(K))
    z = s * np.linalg.solve(s[:, None] * K * s, s * F)
    return np.array([Z[i] @ z[at[i]:at[i + 1]] for i in range(len(Z))]), float(F @ z)


def _fields(m, n, **loads):
    return transfer_fields(m.stations, m.P, m.strains, m.points, m.h, 1.0, n, **loads)


def _every(m, last_rigid=True):
    every = [m.P[0]] + [np.eye(len(m.P[0]))] * N_EL
    return every[:-1] + [m.P[-1]] if last_rigid else every


def test_few_fields_carry_a_tapered_coupled_member(beam):
    """Tip loads: 12 fields a node miss under 1e-3 of the energy, the rigid motions alone 30 %."""
    U, work = _solve(beam, _every(beam), TIP)
    missed = []
    for n in (6, 12, 16):
        f = _fields(beam, n)
        counts = [p.shape[1] for p in f]
        assert counts[0] == counts[-1] == 6 and max(counts) == n     # fewer where little reaches the node
        u, w = _solve(beam, f, TIP)
        missed.append(1.0 - w / work)
    assert missed[0] > 0.2 and 0.0 < missed[2] < missed[1] < 1e-3
    assert np.abs(u - U).max() < 2e-3 * np.abs(U).max()


def test_a_rigid_turn_of_a_tapering_member_stores_nothing(beam):
    """The term added while finding fields must not resist one, though it moves the two sections' nodes by different amounts."""
    e, h = N_EL // 2, beam.h[0]
    a, b = beam.P[e], beam.P[e + 1].copy()
    b[1::3, 5] += h * b[0::3, 0]                                  # turns about z and y carry the next section along
    b[2::3, 4] -= h * b[0::3, 0]
    piece = transfer._element(beam.stations[e], h, beam.strains[e], beam.strains[e + 1], beam.points[e],
                              np.zeros((len(a), 0)))
    U = np.vstack([a, b])
    assert np.abs(np.diag(U.T @ piece.K @ U)).max() < 1e-12 * np.abs(np.diag(piece.K)).max()


def test_a_thin_curved_wall_bends_without_seeming_to_stretch():
    """Each end of the element ovals in its own softest way, which is bending of the wall. The added term must stay
    small beside that. Read on the middle section, where the curvature is not the ends', the same motions stretch the
    wall and the term is 11 times the bending energy."""
    h, C = 0.1, isotropic()
    (a, cells), (b, _) = tube(0.80, 0.002, 48), tube(0.76, 0.002, 48)
    mid = (a + b) / 2
    W, B = point_stiffness(mid, cells, C), [strains(y, cells) for y in (a, b)]
    station = operators(mid, (b - a) / h, cells, C)[0]
    soft, own = [], 0.0
    for y, Bi in zip((a, b), B):
        K, inplane = Bi.T @ W @ Bi, np.arange(len(Bi.T)) % 3 > 0
        w, V = np.linalg.eigh(K[np.ix_(inplane, inplane)])
        u = np.zeros(len(K))
        u[inplane] = V[:, 3] * np.sign(V[0, 3])                 # after the three rigid motions of the plane
        soft.append(u)
        own += w[3]
    U = np.concatenate(soft)
    assert soft[0] @ soft[1] > 0.99
    with_it = transfer._element(station, h, *B, W, np.zeros((len(mid) * 3, 0))).K
    without = transfer._element(station, h, *(0 * Bi for Bi in B), W, np.zeros((len(mid) * 3, 0))).K
    assert 0.0 <= U @ (with_it - without) @ U < 0.01 * h / 12 * own
    stretch = strains(mid, cells) @ (soft[1] - soft[0])
    assert stretch @ W @ stretch > 5.0 * own


def test_the_fields_fit_the_element(beam):
    f = _fields(beam, 10)
    for s, a, b in zip(beam.stations, f, f[1:]):
        assert SectionSpan(s, a, b).rigid_energy(beam.h[0]).max() < 1e-9
    for a, P in zip(f, beam.P):
        assert np.array_equal(a[:, :6], P)
        assert np.linalg.matrix_rank(a) == a.shape[1]
    assert np.allclose(np.abs(f[5][:, 6:]).max(axis=0), 1.0)


def test_a_load_on_the_wall_and_on_a_free_end_needs_its_own_field(beam):
    N = len(beam.P[0])
    pinch = np.zeros(N)
    pinch[2], pinch[-1] = 1e4, -1e4
    line = [pinch if abs(e + 0.5 - 12) < 2 else 0.0 * pinch for e in range(N_EL)]
    _, work = _solve(beam, _every(beam), line=line)
    plain, own = (_solve(beam, _fields(beam, 16, line_loads=ld), line=line)[1]
                  for ld in (None, line))
    assert 1.0 - own / work < 0.5 * (1.0 - plain / work)

    _, work = _solve(beam, _every(beam, False), end=pinch)
    plain, own = (_solve(beam, _fields(beam, 16, ends=("rigid", "free"),
                                               end_loads=ld), end=pinch)[1] for ld in (None, (None, pinch)))
    assert 1.0 - own / work < 0.1 and 1.0 - own / work < 0.25 * (1.0 - plain / work)


def test_what_is_refused(beam):
    args = beam.stations, beam.P, beam.strains, beam.points, beam.h, 1.0
    with pytest.raises(ValueError, match="at least 6"):
        transfer_fields(*args, 5)
    with pytest.raises(ValueError, match="ends"):
        transfer_fields(*args, 8, ends=("rigid", "hinged"))
    with pytest.raises(ValueError, match="rigid end"):
        transfer_fields(*args, 8, end_loads=(None, np.ones(len(beam.P[0]))))
    with pytest.raises(ValueError, match="lengths"):
        transfer_fields(beam.stations, beam.P[1:], *args[2:], 8)
    with pytest.raises(ValueError, match="sets of points"):
        transfer_fields(*args[:2], beam.strains[1:], *args[3:], 8)
    with pytest.raises(ValueError, match="six rows"):
        transfer_fields(*args[:2], [B[1:] for B in beam.strains], *args[3:], 8)
    with pytest.raises(ValueError, match="one array per element"):
        transfer_fields(*args, 8, line_loads=[np.ones(len(beam.P[0]))])
