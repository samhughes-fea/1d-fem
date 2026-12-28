"""LinearSectionFieldBeamElement3D: each node with its own section fields (docs/r/R26)."""

from __future__ import annotations

import importlib
import os

import numpy as np
import pytest

from onedfem.pre_processing.element_library.element_dictionary_keys import SECTION_LOAD_KEY
from onedfem.pre_processing.element_library.element_factory import ElementFactory
from onedfem.pre_processing.element_library.linear.beam.fosdt.section_field import SectionSpan, unused_amplitudes
from onedfem.pre_processing.section_loads import ElementSectionLoad

from section_field_sections import member, operators, rigid, section_nodes, grid, isotropic

SF = "LinearSectionFieldBeamElement3D"


def _elements(spans, L, tmp_path, loads=None):
    n_el = len(spans)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "logs"):
        os.makedirs(tmp_path / sub, exist_ok=True)
    Cls = getattr(importlib.import_module(ElementFactory.ELEMENT_CLASS_MAP[SF]), SF)
    o = dict.fromkeys(("axial", "bending_y", "bending_z", "shear_y", "shear_z", "torsion", "load"), np.full(n_el, 2))
    conn = np.column_stack([np.arange(n_el), np.arange(1, n_el + 1)])
    n = max(max(s.n_fields) for s in spans)
    ed = {"ids": np.arange(n_el), "connectivity": conn, "types": np.array([SF] * n_el),
          "warping": np.zeros(n_el, dtype=np.int8), "integration_orders": o,
          "extra_dofs": np.full(n_el, n - 6), "section_span_per_element": tuple(spans)}
    if loads is not None:
        ed[SECTION_LOAD_KEY] = loads
    x = np.linspace(0.0, L, n_el + 1)
    mat = {k: np.full(n_el, v) for k, v in dict(E=70e9, G=27e9, nu=0.3, rho=0.0).items()}
    sec = {k: np.full(n_el, v) for k, v in dict(A=1e-3, I_x=0.0, I_y=1e-8, I_z=1e-8, J_t=1e-9, kappa=5 / 6,
                                                alpha=0.0, y_sc=0.0, z_sc=0.0, Gamma=1e-9).items()}
    out = []
    for e in range(n_el):
        el = Cls(element_id=e, element_dictionary=ed, grid_dictionary={"coordinates": np.column_stack([x, 0 * x, 0 * x])},
                 material_dictionary=mat, section_dictionary=sec, point_load_array=np.empty((0, 9)),
                 distributed_load_array=np.empty((0, 9)), job_results_dir=str(tmp_path))
        el.logger_operator = None
        out.append(el)
    return out, n, conn


def _solve(spans, L, tmp_path, tip=None, line=None):
    """Clamped at node 0; the last node carries the rigid motions only. Returns (nodal amplitudes, work of the loads)."""
    loads = None if line is None else [ElementSectionLoad(line=f) for f in line]
    els, n, conn = _elements(spans, L, tmp_path, loads)
    N = n * (len(spans) + 1)
    K, F = np.zeros((N, N)), np.zeros(N)
    for el in els:
        g = el.assemble_global_dof_indices()
        K[np.ix_(g, g)] += el.element_stiffness_matrix().K_e
        F[g] += el._wall_load_vector()
    for k, v in (tip or {}).items():
        F[N - n + k] += v
    held = set(range(n)) | {n * a + k for a, k in unused_amplitudes(spans, conn)}
    free = np.array([i for i in range(N) if i not in held])
    c = np.zeros(N)
    c[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])
    return c.reshape(-1, n), float(F @ c)


def _fields(m, i, kind, rng=None, k=4):
    """Fields of node ``i``: every unknown, the rigid motions, or those and ``k`` random ones."""
    P = rigid(m.nodes[i])
    if kind == "rigid":
        return P
    Q = np.linalg.qr(P)[0]
    if kind == "all":
        return np.hstack([P, np.linalg.svd(np.eye(len(P)) - Q @ Q.T)[0][:, :len(P) - 6]])
    return np.hstack([P, rng.standard_normal((len(P), k))])


def _spans(m, fields):
    return [SectionSpan(s, a, b) for s, a, b in zip(m.stations, fields, fields[1:])]


def _unreduced(m, tip, line=None):
    """The beam with every nodal unknown, assembled here from the strain energy: the last section rigid."""
    n_el, N, h = len(m.stations), m.stations[0].size, m.L / len(m.stations)
    K, F = np.zeros((N * (n_el + 1),) * 2), np.zeros(N * (n_el + 1))
    I = np.eye(N)
    G = np.block([[-I / h, I / h], [I / 2, I / 2]])
    for e, s in enumerate(m.stations):
        ix = slice(N * e, N * (e + 2))
        K[ix, ix] += h * G.T @ np.block([[s.xx, s.xs], [s.xs.T, s.ss]]) @ G
        if line is not None:
            F[ix] += h / 2 * np.r_[line[e], line[e]]
    Z = np.zeros((N * (n_el + 1), N * (n_el - 1) + 6))
    Z[N:N * n_el, :-6] = np.eye(N * (n_el - 1))
    Z[N * n_el:, -6:] = rigid(m.nodes[-1])
    f = Z.T @ F
    for k, v in tip.items():
        f[Z.shape[1] - 6 + k] += v
    z = np.linalg.solve(Z.T @ K @ Z, f)
    return z[-6:], float(f @ z)


TIP = {0: 1e4, 1: 1e3, 2: 2e3, 3: 300.0, 4: 150.0, 5: -80.0}


@pytest.fixture(scope="module")
def tapered():
    return member(1.2, 4)


def test_rigid_motions_strain_nothing(tapered, tmp_path):
    """Also where the section changes shape nonlinearly along the member."""
    rng = np.random.default_rng(1)
    fields = [_fields(tapered, i, "some", rng) for i in range(5)]
    els, n, _ = _elements(_spans(tapered, fields), tapered.L, tmp_path)
    for el in els:
        K, L = el.element_stiffness_matrix().K_e, el.L
        assert np.allclose(K, K.T)
        eig = np.linalg.eigvalsh(K / np.abs(np.diag(K)).max())
        assert eig.min() > -1e-12
        R = np.zeros((el._n_dof, 6))
        R[:6, :], R[6:12, :] = np.eye(6), np.eye(6)
        R[8, 4], R[7, 5] = -L, L
        assert np.abs(np.diag(R.T @ K @ R)).max() < 1e-12 * np.abs(np.diag(K)).max()


def test_refuses_a_station_that_strains_under_a_rigid_motion(tapered, tmp_path):
    """A station on the member's own middle section, not on the lines between the ends, is refused."""
    _, cells = grid(2)
    h, x = 0.6, 0.3
    rate = (section_nodes(x + 1e-5) - section_nodes(x - 1e-5)) / 2e-5
    st, _ = operators(section_nodes(x), 1.05 * rate, cells, isotropic())
    span = SectionSpan(st, rigid(section_nodes(0.0)), rigid(section_nodes(h)))
    with pytest.raises(ValueError, match="rigid motion"):
        _elements([span], h, tmp_path)


def test_every_unknown_kept_is_the_unreduced_beam(tapered, tmp_path):
    fields = [_fields(tapered, i, "all") for i in range(4)] + [rigid(tapered.nodes[-1])]
    c, work = _solve(_spans(tapered, fields), tapered.L, tmp_path, TIP)
    tip, ref = _unreduced(tapered, TIP)
    np.testing.assert_allclose(c[-1, :6], tip, rtol=1e-8, atol=1e-8 * np.abs(tip).max())
    assert work == pytest.approx(ref, rel=1e-9)


def test_fewer_fields_only_stiffen_and_counts_may_differ(tapered, tmp_path):
    """Nested fields, a different number at every node: the work of the loads grows towards the unreduced beam's.
    Mixing one node's fields among themselves changes nothing."""
    rng = np.random.default_rng(2)
    big = [_fields(tapered, i, "some", rng, 12) for i in range(4)]
    end = rigid(tapered.nodes[-1])
    _, ref = _unreduced(tapered, TIP)
    work = []
    for k in (0, 3, 6):
        f = [Phi[:, :6 + k + (i if k else 0)] for i, Phi in enumerate(big)] + [end]
        work.append(_solve(_spans(tapered, f), tapered.L, tmp_path, TIP)[1])
    assert work[0] < work[1] < work[2] < ref
    turned = list(f)
    T = np.eye(f[1].shape[1])
    T[6:, 6:] = -rng.standard_normal((T.shape[0] - 6,) * 2)
    turned[1] = f[1] @ T
    assert _solve(_spans(tapered, turned), tapered.L, tmp_path, TIP)[1] == pytest.approx(work[2], rel=1e-8)


def test_slender_uniform_beam_is_the_closed_form(tmp_path):
    """Isotropic rectangle 0.3 x 0.2, L = 6 m, every unknown kept: tip load and torque against beam theory."""
    E, nu, L = 70e9, 0.3, 6.0
    m = member(L, 24, taper=False)
    fields = [_fields(m, i, "all") for i in range(24)] + [rigid(m.nodes[-1])]
    b, h, F = 0.3, 0.2, 1e4
    c, _ = _solve(_spans(m, fields), L, tmp_path, {2: F})
    G = E / (2 * (1 + nu))
    assert c[-1, 2] == pytest.approx(F * L ** 3 / (3 * E * b * h ** 3 / 12) + F * L / (5 / 6 * G * b * h), rel=5e-3)
    # torque: the clamp and the rigid tip hold the warping, a constant that the difference of two lengths removes.
    # 3 x 3 elements in the section: its Saint-Venant constant is 0.4 % high (1.7 % on 2 x 2)
    twist = []
    for n_el in (10, 20):
        m = member(L * n_el / 20, n_el, taper=False, n=3)
        every = _fields(m, 0, "all")
        c, _ = _solve(_spans(m, [every] * n_el + [rigid(m.nodes[-1])]), m.L, tmp_path, {3: F})
        twist.append(c[-1, 3])
    r = h / b
    J = b * h ** 3 / 3 * (1 - 192 / np.pi ** 5 * r * sum(np.tanh(k * np.pi / 2 / r) / k ** 5 for k in range(1, 40, 2)))
    assert twist[1] - twist[0] == pytest.approx(F * L / 2 / (G * J), rel=5e-3)


def test_load_on_the_section_mesh_and_mass(tapered, tmp_path):
    """A z force on part of the section, on each end's own fields; the mass of a rigid translation."""
    line = []
    for a in tapered.area:
        f = np.zeros(3 * len(a))
        f[2::3] = 1e4 * a * (np.arange(len(a)) % 3 == 0)
        line.append(f)
    fields = [_fields(tapered, i, "all") for i in range(4)] + [rigid(tapered.nodes[-1])]
    spans = _spans(tapered, fields)
    c, work = _solve(spans, tapered.L, tmp_path, line=line)
    tip, ref = _unreduced(tapered, {}, line)
    assert work == pytest.approx(ref, rel=1e-9)
    np.testing.assert_allclose(c[-1, :6], tip, rtol=1e-8, atol=1e-8 * np.abs(tip).max())
    els, n, _ = _elements(spans, tapered.L, tmp_path)
    q = np.zeros(els[0]._n_dof)
    q[[1, 7]] = 1.0
    assert q @ els[0].element_mass_matrix().M_e @ q == pytest.approx(2700.0 * tapered.area[0].sum() * els[0].L, rel=1e-12)


def test_nodes_with_fewer_fields_are_held_and_shared_fields_are_checked(tapered):
    rng = np.random.default_rng(3)
    f = [_fields(tapered, i, "some", rng, k) for i, k in enumerate((2, 4, 3, 4))] + [rigid(tapered.nodes[-1])]
    spans = _spans(tapered, f)
    conn = np.column_stack([np.arange(4), np.arange(1, 5)])
    assert unused_amplitudes(spans, conn) == [(0, 8), (0, 9), (2, 9)] + [(4, k) for k in range(6, 10)]
    spans[1] = SectionSpan(spans[1].station, -f[1], f[2])
    with pytest.raises(ValueError, match="different section fields"):
        unused_amplitudes(spans, conn)
