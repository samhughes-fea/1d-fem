"""Section forces, strains and energy of the corotational beams at large rotation (PP-007).

- **Equilibrium** (equations): a cantilever bent and twisted in two planes by a dead tip force ``P``.
  At any section the force is ``P`` and the moment ``(x_tip - x) x P``, turned to the section's own
  axes. Straight along x, turned off x with a twist, and precurved.
- **Work** (equations): the energy of the Gauss points is the work of the load over the path.
- **Large twist** (equations): the torque of every section is the tip torque, with a tension that
  makes the Wagner term 2 % of it.
"""

from __future__ import annotations

import numpy as np
import pytest

from onedfem.pre_processing.element_library.nonlinear.large_rotations.corotational.utilities import (
    rotation_exp,
    rotation_log,
)
from tests.test_corotational_frames import CR_BS, CR_EB, CR_TS, RECT, _assemble, _mesh, _newton, _tip
from tests.test_element_frames import _line
from tests.test_second_order import E

CR_RD, CR_LV = "CorotationalReddyBeamElement3D", "CorotationalLevinsonBeamElement3D"


def _states(mesh, U):
    """``(element index, Gauss point, strain, stress, energy)`` of every point."""
    for e, (el, g) in enumerate(zip(mesh.elements, mesh.maps)):
        gauss = el.element_stiffness_matrix().gauss_data
        for gp, state in zip(gauss, el.gauss_point_states(U[g], gauss)):
            yield (e, gp, *state)


def _reference(mesh, points, U, P, e, xi):
    """``[N, M_y, M_z, V_y, V_z, T]`` in the element's signs, from equilibrium of the deformed beam."""
    V, el, a = U.reshape(-1, mesh.dpn), mesh.elements[e], 0.5 * (1.0 + xi)
    x = points + V[:, :3]
    if getattr(el, "_cr_chord_R", None) is None:
        rest = el._E0
    else:
        chain = el._frame_chain
        rest = chain.frames[min(int(a * chain.m), chain.m - 1)]
    R1, R2 = (rotation_exp(V[n, 3:6]) @ rest for n in (e, e + 1))
    R = R1 @ rotation_exp(a * rotation_log(R1.T @ R2))
    F, M = R.T @ P, R.T @ np.cross(x[-1] - (1.0 - a) * x[e] - a * x[e + 1], P)
    return np.array([F[0], -M[1], M[2], F[1], F[2], M[0]])


GEOMETRY = {"straight": {}, "turned": {"twist": 30.0}, "curved": {"curvature": [0.0, 0.3, 0.2]}}


@pytest.mark.parametrize("geometry", GEOMETRY)
@pytest.mark.parametrize("etype", [CR_EB, CR_TS, CR_RD, CR_LV, CR_BS])
def test_section_forces_are_in_equilibrium_with_the_tip_force(etype, geometry):
    """Tolerances, as fractions of the load and the largest moment: 8 % axial and moments (the element gives
    its mean, and its sections turn and its lever arm changes along it; both halve with the element length,
    checked below), 0.2 % shear, which comes from the element's nodal force."""
    n = 8
    d = np.array([1.0, 2.0, -2.0]) / 3.0 if geometry == "turned" else np.array([1.0, 0.0, 0.0])
    points = _line([0, 0, 0], d, 1.0, n)
    mesh = _mesh(etype, points, **GEOMETRY[geometry])
    K = np.linalg.inv(np.asarray(mesh.elements[0].section_analysis.stiffness)) if etype == CR_BS else None
    EI = E * RECT["I_y"] if K is None else 0.12 / max(K[1, 1], K[2, 2])     # a channel twists more
    P = np.array([0.2, 0.5, 0.8]) * EI
    U = _newton(mesh, _tip(mesh, n, [*P, 0, 0, 0]), list(range(mesh.dpn)), 6, tol=3e-8)
    assert np.abs(U.reshape(-1, mesh.dpn)[-1, 3:6]).max() > (0.08 if etype == CR_BS else 0.25)
    got, ref = [], []
    for e, gp, _, stress, _ in _states(mesh, U):
        got.append(stress[:6])
        ref.append(_reference(mesh, points, U, P, e, float(gp.xi)))
    error = np.abs(np.array(got) - np.array(ref)).max(axis=0)
    load, moment = np.linalg.norm(P), np.abs(np.array(ref)[:, 1:3]).max()
    assert error[0] < 0.08 * load
    assert (error[1:3] < 0.08 * moment).all()
    if etype in (CR_TS, CR_BS):
        assert (error[3:5] < 2e-3 * load).all()
    if etype != CR_BS:      # a Benscoter beam's torque row leaves out the part its warping carries, as in linear jobs
        assert error[5] < 0.08 * moment


@pytest.mark.parametrize("etype", [CR_EB, CR_TS, CR_RD])
def test_the_error_falls_with_the_element_length(etype):
    worst = []
    P = np.array([0.2, 0.5, 0.8]) * E * RECT["I_y"]
    for n in (8, 16):
        points = _line([0, 0, 0], [1, 0, 0], 1.0, n)
        mesh = _mesh(etype, points)
        U = _newton(mesh, _tip(mesh, n, [*P, 0, 0, 0]), list(range(mesh.dpn)), 6, tol=3e-8)
        d = np.array([s[:6] - _reference(mesh, points, U, P, e, float(gp.xi)) for e, gp, _, s, _ in _states(mesh, U)])
        worst.append(np.abs(d[:, [0, 1, 2, 5]]).max(axis=0))
    assert (worst[1] < 0.6 * worst[0]).all()


@pytest.mark.parametrize("etype", [CR_EB, CR_TS, CR_RD])
def test_large_twist_under_tension(etype):
    """0.6 rad per metre and 0.3 % axial strain. Torque and tension to 1e-8 (Newton's stopping rule), the
    energy to 1e-4 of the work (trapezoidal rule on 20 steps)."""
    n = 4
    mesh = _mesh(etype, _line([0, 0, 0], [1, 0, 0], 1.0, n))
    GJ = float(mesh.elements[0].section_analysis.stiffness[5, 5])
    N, T = 0.003 * E * RECT["A"], 0.6 * GJ
    F, fixed = _tip(mesh, n, [N, 0, 0, T, 0, 0]), list(range(mesh.dpn))
    free, U, work = np.arange(mesh.dpn, mesh.n), np.zeros(mesh.n), 0.0
    for k in range(20):
        last = U.copy()
        for _ in range(12):
            Fi, Kt = _assemble(mesh, U)
            U[free] += np.linalg.solve(Kt[np.ix_(free, free)], ((k + 1) / 20 * F - Fi)[free])
        work += (k + 0.5) / 20 * F @ (U - last)
    assert np.abs(U[fixed]).max() == 0.0
    energy = 0.0
    for _, gp, strain, stress, w in _states(mesh, U):
        assert stress[0] == pytest.approx(N, rel=1e-8)
        assert stress[5] == pytest.approx(T, rel=1e-8)
        assert GJ * strain[5] < 0.985 * T            # the rest is the pull of the stretched fibres
        energy += w * gp.weight * gp.jacobian
    assert energy == pytest.approx(work, rel=1e-4)
