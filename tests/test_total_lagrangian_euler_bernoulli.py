"""``NonlinearEulerBernoulliBeamElement3D`` against the theory it stands for (bugs EL-015 and EL-016).

The theory is von Karman's: axial strain ``u' + (u'^2 + v'^2 + w'^2) / 2`` and a linear curvature.
A cantilever of length ``L`` under a dead tip force ``P`` then has no axial force, so (equations)

- its deflection is the linear beam's, ``P L^3 / (3 E I)``;
- so ``u' + u'^2 / 2 = -v'^2 / 2``, and its tip is pulled in by ``int 1 - sqrt(1 - v'^2) dx``;
- pushed along its axis instead, it buckles at ``pi^2 E I / (4 L^2)``.

Against the elastica (the exact answer) the deflection is 0.1 % too large at a tip rotation of 0.05 rad
and 2.8 % at 0.24 rad: that is the theory's error, and jobs warn above 0.1 rad.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pytest

import test_nonlinear_beams_shared as shared
from test_nonlinear_eb_internal_force_consistency import _cantilever_dicts

NAME, SIDE, N_EL = "NonlinearEulerBernoulliBeamElement3D", 0.01, 8


def _tip(monkeypatch, root: Path, alpha: float, order: int, element: str = NAME) -> np.ndarray:
    """The tip's six displacements at ``P L^2 / EI = alpha`` with ``order`` integration points."""
    from onedfem.workflow_orchestrator.run_job import process_job

    monkeypatch.setattr(shared, "SIDE", SIDE)
    monkeypatch.setattr(shared, "N_EL", N_EL)
    job, res = root / "job", root / "results"
    shared._write(job, element, "square", 0.0, alpha * shared.E * shared._inertia("square"), 4)
    text = (job / "element.txt").read_text(encoding="utf-8")
    assert " 2 2 2 1 1 2 2" in text
    (job / "element.txt").write_text(text.replace(" 2 2 2 1 1 2 2", f" {order} {order} {order} 1 1 2 2"),
                                     encoding="utf-8")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1)[:, 1]
    return U.reshape(N_EL + 1, -1)[-1]


def _element(tmp_path: Path, length: float, order: int):
    from onedfem.pre_processing.element_library.nonlinear import NonlinearEulerBernoulliBeamElement3D

    grid, elements, material, section = _cantilever_dicts(L=length)
    for k in ("axial", "bending_y", "bending_z", "torsion"):
        elements["integration_orders"][k] = np.array([order])
    for sub in ("element_stiffness_matrices", "element_force_vectors", "logs"):
        (tmp_path / sub).mkdir(exist_ok=True)
    return NonlinearEulerBernoulliBeamElement3D(
        element_id=0, element_dictionary=elements, grid_dictionary=grid, material_dictionary=material,
        section_dictionary=section, point_load_array=np.empty((0, 9)), distributed_load_array=np.empty((0, 9)),
        job_results_dir=str(tmp_path))


@pytest.mark.parametrize("order", [2, 3, 4])
def test_a_cantilever_follows_its_theory_with_any_number_of_points(tmp_path, monkeypatch, order):
    """0.24 rad. Tolerance 1e-3: the axial strain is zero in the mean of each of 8 elements, not at each
    point. With EL-016, 3 points gave a tenth of the deflection."""
    alpha = 0.5
    tip = _tip(monkeypatch, tmp_path, alpha, order)
    assert tip[2] == pytest.approx(alpha / 3, rel=1e-3)
    x, w = np.polynomial.legendre.leggauss(12)
    slope = alpha * ((x + 1) / 2 - ((x + 1) / 2) ** 2 / 2)
    assert -tip[0] == pytest.approx(float(w / 2 @ (1 - np.sqrt(1 - slope ** 2))), rel=1e-3)


@pytest.mark.parametrize("order", [2, 3])
def test_the_tangent_is_the_derivative_of_the_force(tmp_path, order):
    """Numerics: central differences at rotations of about 0.3 rad. Their own error is below 1e-8."""
    el = _element(tmp_path, 0.5, order)
    U, h = np.random.default_rng(1).standard_normal(12) * 0.3, 1e-6
    fd = np.column_stack([(el.internal_force_vector(U + h * e) - el.internal_force_vector(U - h * e)) / (2 * h)
                          for e in np.eye(12)])
    assert np.linalg.norm(el.tangent_stiffness_matrix(U) - fd) < 1e-8 * np.linalg.norm(fd)


@pytest.mark.parametrize("order", [2, 3])
def test_a_small_rigid_rotation_does_not_stretch_the_element(tmp_path, order):
    """In both planes. The strain left is the theory's own ``u'^2 / 2 = t^4 / 8``; EL-016 gave ``0.1 t^2``."""
    el, t = _element(tmp_path, 1.0, order), 1e-2
    for shift, turns, sign in ((7, (5, 11), 1.0), (8, (4, 10), -1.0)):
        U = np.zeros(12)
        U[6], U[shift], U[list(turns)] = -t * t / 2, t, sign * t
        for E in el.strain_at_gauss_points(U):
            assert E[0] == pytest.approx(t ** 4 / 8, rel=1e-4)
            np.testing.assert_allclose(E[1:], 0.0, atol=1e-14)


@pytest.mark.parametrize("order", [2, 3])
@pytest.mark.parametrize("dofs", [(1, 5), (2, 4)])
def test_the_tangent_of_a_pushed_column_is_singular_at_the_euler_load(tmp_path, order, dofs):
    """8 elements, 1e-3: the pre-buckling shortening and the mesh give less. The old tangent gave 0.56 in x-z."""
    from scipy.optimize import brentq

    n, el = 8, _element(tmp_path, 1.0 / 8, order)
    EA, EI = np.diag(el.material_stiffness_operator.assembly_form())[:2]
    free = [6 * i + d for i in range(1, n + 1) for d in dofs]

    def lowest(ratio):
        U = np.zeros(12)
        load = ratio * np.pi ** 2 * EI / 4
        U[6] = brentq(lambda x: el.internal_force_vector(np.r_[np.zeros(6), x, np.zeros(5)])[6] + load,
                      -2 * load / EA / n, 0.0)
        k, K = el.tangent_stiffness_matrix(U), np.zeros((6 * n + 6,) * 2)
        for i in range(n):
            K[6 * i:6 * i + 12, 6 * i:6 * i + 12] += k
        return np.linalg.eigvalsh(K[np.ix_(free, free)])[0]

    assert brentq(lowest, 0.5, 1.5) == pytest.approx(1.0, abs=1e-3)


@pytest.mark.parametrize("element", [NAME, "NonlinearTimoshenkoBeamElement3D", "NonlinearReddyBeamElement3D",
                                     "NonlinearLevinsonBeamElement3D"])
def test_a_job_that_turns_past_the_theory_warns(tmp_path, monkeypatch, element):
    """0.05 rad is quiet and 0.12 rad warns, once."""
    seen: list[str] = []
    handler = logging.Handler()
    handler.emit = lambda record: seen.append(record.getMessage())  # type: ignore[method-assign]
    log = logging.getLogger("onedfem.processing.common.bending_mesh_check")
    log.addHandler(handler)
    try:
        _tip(monkeypatch, tmp_path / "small", 0.1, 2, element)
        assert seen == []
        _tip(monkeypatch, tmp_path / "large", 0.25, 2, element)
        assert len(seen) == 1 and "EL-015" in seen[0]
    finally:
        log.removeHandler(handler)
