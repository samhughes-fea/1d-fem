"""SV-006: Newton accepts an increment whose residual has stalled at the round-off floor.

A stiff mode (a large shear or axial stiffness ``k``) carries a rounding error of about
``eps k |u|`` in its internal force, so a residual tolerance below that floor can never be
met. ``solve_newton_equilibrium`` accepts the state once the correction is at round-off
of ``|u|`` and the residual has stopped falling, and still refuses a state that is not
converged.
"""

from __future__ import annotations

import numpy as np

from onedfem.processing.common.nonlinear_equilibrium import (
    newton_step_at_round_off,
    solve_newton_equilibrium,
)


def _solve(residual, tangent, u0, *, tol=1e-9, max_iter=40):
    state = {}

    def build_system(U):
        r = residual(U)
        state["r"], state["U"] = r, U
        n = float(np.linalg.norm(r))
        return n, n, r

    def solve_step(_it, _lam):
        return np.linalg.solve(np.atleast_2d(tangent(state["U"])), state["r"])

    return solve_newton_equilibrium(
        U_global=np.asarray(u0, dtype=float), F_ext_global=np.ones(1), load_factor=1.0,
        load_increment_index=1, newton_tol=tol, newton_max_iter=max_iter, newton_tol_delta_u=1e-10,
        newton_relative_tol=1e-10, newton_relative_reference="first_residual",
        build_system=build_system, solve_condensed_step=solve_step, reconstruct_delta=lambda d: d,
        condensed_residual_norm=lambda U, F: float(np.linalg.norm(residual(U))),
        iteration_callback=lambda rec: None,
    )


def test_residual_stalled_at_round_off_is_accepted():
    # f - k u carrying a rounding error of a few eps |f| (as a stiff mode's internal force does):
    # with f = 1e8 the floor is about 1e-7, a hundred times the absolute tolerance
    k, f = 1.0, 1.0e8
    eps = np.finfo(float).eps
    rng = np.random.default_rng(0)
    res = _solve(lambda u: np.array([f - k * u[0] + 4 * eps * f * rng.standard_normal()]),
                 lambda u: np.array([[k]]), [0.0])
    assert res.converged and res.round_off_floor
    assert res.iterations_used < 10
    assert abs(res.U_global[0] - f / k) < 1e-13 * f / k


def test_ordinary_convergence_is_not_flagged():
    res = _solve(lambda u: np.array([1.0 - u[0] - u[0] ** 3]), lambda u: np.array([[1.0 + 3 * u[0] ** 2]]), [0.0])
    assert res.converged and not res.round_off_floor


def test_slow_convergence_with_a_wrong_tangent_is_not_accepted_early():
    # the tangent is 1000 times too stiff: each step removes 0.1 % of the error, so the
    # residual keeps falling slowly and the steps are far above round-off
    res = _solve(lambda u: np.array([1.0 - u[0]]), lambda u: np.array([[1000.0]]), [0.0], max_iter=30)
    assert not res.converged
    assert not res.round_off_floor


def test_step_at_round_off():
    eps = np.finfo(float).eps
    assert newton_step_at_round_off(10 * eps * 1e-4, 1e-4)
    assert not newton_step_at_round_off(1e-12, 1e-4)
    assert not newton_step_at_round_off(1e-30, 0.0)
