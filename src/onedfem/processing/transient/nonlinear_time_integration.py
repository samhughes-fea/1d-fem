# processing/transient/nonlinear_time_integration.py
"""Implicit time integration of the geometrically nonlinear equations of motion.

Equation of motion
------------------
At time ``t`` the discrete balance on the free DOFs is::

    M a + C v + F_int(u) = F_ext(t, u)

``F_int(u)`` is the element internal force (``internal_force_vector`` of each element, or
``K_e u_e`` for a linear element), so the same corotational, total Lagrangian, updated
Lagrangian and geometrically exact elements as the nonlinear static runner apply. ``F_ext``
holds the dead loads ``F(t)`` and, optionally, follower loads ``g(t, u)`` that turn with the
nodes.

Scheme
------
Hilber-Hughes-Taylor (HHT-alpha), with the Newmark updates::

    a_{n+1} = (u_{n+1} - u_n) / (beta dt^2) - v_n / (beta dt) - (1 / (2 beta) - 1) a_n
    v_{n+1} = v_n + dt ((1 - gamma) a_n + gamma a_{n+1})

and the balance taken at ``n + 1 + alpha`` for the forces (``-1/3 <= alpha <= 0``)::

    r(u_{n+1}) = (1 + alpha) F_ext,n+1 - alpha F_ext,n
                 - M a_{n+1} - (1 + alpha) (C v_{n+1} + F_int,n+1) + alpha (C v_n + F_int,n) = 0

``alpha = 0`` with ``beta = 1/4``, ``gamma = 1/2`` is the trapezoidal rule (no numerical
dissipation; the linear scheme of :func:`~onedfem.processing.transient.time_integration.newmark_integrate`).
``alpha < 0`` with ``beta = (1 - alpha)^2 / 4`` and ``gamma = 1/2 - alpha`` damps the
high-frequency content that a stiff axial or shear mode of a nonlinear beam can pump energy
into, while keeping second-order accuracy.

Newton
------
Each step solves ``r(u_{n+1}) = 0`` by Newton with the consistent Jacobian::

    J = M / (beta dt^2) + (1 + alpha) (gamma / (beta dt) C + K_T(u) + K_L(u))

``K_T`` is the element tangent stiffness (``tangent_stiffness_matrix``) and ``K_L = -dg/du``
the follower-load stiffness. The step predictor is ``u_{n+1} = u_n``.

Inertia
-------
``M`` is the reference-configuration mass (constant). For translations this is the exact
kinetic energy of the nodal motion. Rotary inertia is carried with the same constant matrix
acting on the rotation-vector rates, so the gyroscopic terms of the rotary inertia are left
out; they are of order ``rho I / (rho A L_e^2)`` against the translational inertia and
vanish for a slender beam.

Energy
------
The step's energy terms use the trapezoidal rule on the converged states, so their sum
``E_kin + W_int + W_damp - W_ext`` stays at its initial value to the accuracy of the
scheme. For a linear system with ``alpha = 0`` the balance is exact.

Public API
----------
NonlinearTransientResult, integrate_nonlinear_transient.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Callable, List, Optional, Tuple

import numpy as np
from scipy.sparse import csr_matrix, spmatrix
from scipy.sparse.linalg import spsolve

__all__ = ["NonlinearTransientResult", "hht_parameters", "integrate_nonlinear_transient"]

_logger = logging.getLogger(__name__)

# a Newton step whose residual no longer falls, while its update is below ``tolerance_delta_u``,
# is accepted when the residual is below this fraction of the step's force scale
_STALL_FRACTION = 1e-5

InternalState = Callable[[np.ndarray], Tuple[np.ndarray, spmatrix]]
FollowerState = Callable[[float, np.ndarray], Tuple[np.ndarray, Optional[spmatrix]]]


@dataclass
class NonlinearTransientResult:
    """Time histories on the full DOF vector, and the Newton and energy record of each step.

    ``energy`` has one row per time point and the columns ``kinetic``, ``internal_work``,
    ``damping_work``, ``external_work`` and ``balance`` (sum minus its initial value).
    ``newton_iterations`` and ``residual_norms`` have one entry per step (``n_steps``).
    """

    U: np.ndarray
    V: np.ndarray
    A: np.ndarray
    t_grid: np.ndarray
    newton_iterations: np.ndarray
    residual_norms: np.ndarray
    energy: np.ndarray
    converged: bool
    steps_completed: int
    energy_columns: Tuple[str, ...] = ("kinetic", "internal_work", "damping_work", "external_work", "balance")
    messages: List[str] = field(default_factory=list)


def hht_parameters(alpha: float) -> Tuple[float, float, float]:
    """``(alpha, beta, gamma)`` of HHT-alpha for ``-1/3 <= alpha <= 0``."""
    a = float(alpha)
    if not -1.0 / 3.0 - 1e-12 <= a <= 0.0:
        raise ValueError(f"HHT alpha must lie in [-1/3, 0], got {alpha!r}")
    return a, (1.0 - a) ** 2 / 4.0, 0.5 - a


def integrate_nonlinear_transient(
    *,
    M: spmatrix,
    C: Optional[spmatrix],
    internal_state: InternalState,
    external_force: Callable[[float], np.ndarray],
    t_grid: np.ndarray,
    fixed_dofs: np.ndarray,
    u0: Optional[np.ndarray] = None,
    v0: Optional[np.ndarray] = None,
    follower_state: Optional[FollowerState] = None,
    alpha: float = 0.0,
    beta: Optional[float] = None,
    gamma: Optional[float] = None,
    tolerance: float = 1e-8,
    relative_tolerance: float = 1e-6,
    tolerance_delta_u: float = 1e-10,
    max_iterations: int = 30,
    after_step: Optional[Callable[[int, np.ndarray], None]] = None,
) -> NonlinearTransientResult:
    """Integrate ``M a + C v + F_int(u) = F(t) + g(t, u)`` with HHT-alpha and Newton.

    Parameters
    ----------
    M, C : sparse (n, n)
        Mass and damping (``C`` may be ``None``). Constant over the run.
    internal_state : callable
        ``u -> (F_int(u), K_T(u))`` on the full DOF vector.
    external_force : callable
        ``t -> F(t)`` dead load on the full DOF vector.
    t_grid : array
        Time points, ``t_grid[0]`` the initial time.
    fixed_dofs : array of int
        DOFs held at their initial value (zero velocity and acceleration).
    u0, v0 : array, optional
        Initial displacement and velocity (zero by default).
    follower_state : callable, optional
        ``(t, u) -> (g, K_L)``: follower load and its load stiffness ``-dg/du``.
    alpha : float
        HHT parameter in ``[-1/3, 0]``. ``beta`` and ``gamma`` default to the HHT values.
    tolerance, relative_tolerance : float
        Newton stops when ``||r|| <= tolerance + relative_tolerance * r_ref`` and
        ``||du|| <= tolerance_delta_u (1 + ||u||)``; ``r_ref`` is the largest of the norms of
        the inertia, internal and external forces of the step. A step whose residual stops
        falling (round-off in a stiff element) is accepted once ``||du||`` is below tolerance and
        ``||r|| <= 1e-5 r_ref``.
    max_iterations : int
        Newton iterations per step; the run stops at the first step that fails.
    after_step : callable, optional
        ``(step, u)`` after each converged step (updated Lagrangian elements re-reference here).
    """
    t_grid = np.asarray(t_grid, dtype=np.float64).ravel()
    n = int(M.shape[0])
    a_h, b_h, g_h = hht_parameters(alpha)
    beta = b_h if beta is None else float(beta)
    gamma = g_h if gamma is None else float(gamma)
    M = csr_matrix(M, dtype=np.float64)
    C = None if C is None or getattr(C, "nnz", 1) == 0 else csr_matrix(C, dtype=np.float64)

    fixed = np.unique(np.asarray(fixed_dofs, dtype=np.int64).ravel())
    free = np.setdiff1d(np.arange(n), fixed)
    Mff = M[free][:, free].tocsc()
    Cff = C[free][:, free].tocsc() if C is not None else None

    def _f(vec):
        return vec[free]

    def external(t: float, u: np.ndarray) -> Tuple[np.ndarray, Optional[spmatrix]]:
        F = np.asarray(external_force(t), dtype=np.float64).ravel().copy()
        K_L = None
        if follower_state is not None:
            g, K_L = follower_state(t, u)
            F = F + np.asarray(g, dtype=np.float64).ravel()
        return F, K_L

    n_t = t_grid.size
    U = np.zeros((n_t, n))
    V = np.zeros((n_t, n))
    A = np.zeros((n_t, n))
    energy = np.zeros((n_t, 5))
    iters = np.zeros(max(n_t - 1, 0), dtype=np.int64)
    rnorm = np.full(max(n_t - 1, 0), np.nan)

    U[0] = 0.0 if u0 is None else np.asarray(u0, dtype=np.float64).ravel()
    V[0] = 0.0 if v0 is None else np.asarray(v0, dtype=np.float64).ravel()
    V[0, fixed] = 0.0
    Fi_n, _ = internal_state(U[0])
    Fi_n = np.asarray(Fi_n, dtype=np.float64).ravel()
    Fe_n, _ = external(t_grid[0], U[0])
    damp_n = C @ V[0] if C is not None else np.zeros(n)
    A[0, free] = spsolve(Mff, _f(Fe_n - Fi_n - damp_n)) if free.size else 0.0
    energy[0, 0] = 0.5 * V[0] @ (M @ V[0])

    converged_all = True
    steps_done = 0
    messages: List[str] = []
    for k in range(n_t - 1):
        dt = float(t_grid[k + 1] - t_grid[k])
        if dt <= 0.0:
            raise ValueError("t_grid must increase")
        c0 = 1.0 / (beta * dt * dt)
        c2 = 1.0 / (beta * dt)
        c3 = 1.0 / (2.0 * beta) - 1.0
        t1 = float(t_grid[k + 1])
        u_n, v_n, a_n = U[k], V[k], A[k]
        u = u_n.copy()
        ok = False
        r_norm = np.nan
        r_prev = np.inf
        du_norm = np.inf
        for it in range(1, max_iterations + 1):
            a = c0 * (u - u_n) - c2 * v_n - c3 * a_n
            v = v_n + dt * ((1.0 - gamma) * a_n + gamma * a)
            Fi, K_T = internal_state(u)
            Fi = np.asarray(Fi, dtype=np.float64).ravel()
            Fe, K_L = external(t1, u)
            inert = M @ a
            damp = C @ v if C is not None else 0.0
            r = ((1.0 + a_h) * Fe - a_h * Fe_n) - inert - (1.0 + a_h) * (damp + Fi) + a_h * (damp_n + Fi_n)
            r_f = _f(r)
            r_norm = float(np.linalg.norm(r_f))
            r_ref = max(np.linalg.norm(_f(inert)), np.linalg.norm(_f(Fi)), np.linalg.norm(_f(Fe)), 1e-300)
            res_ok = r_norm <= tolerance + relative_tolerance * r_ref
            if it > 1 and du_norm <= tolerance_delta_u * (1.0 + np.linalg.norm(u)):
                # stalled at round-off: the internal force of a stiff axial or shear mode carries
                # an error of about eps * K u, so its residual cannot fall below that
                stalled = r_norm >= 0.5 * r_prev and r_norm <= _STALL_FRACTION * r_ref
                if res_ok or stalled:
                    ok = True
                    break
            r_prev = r_norm
            K = csr_matrix(K_T, dtype=np.float64)
            if K_L is not None:
                K = K + csr_matrix(K_L, dtype=np.float64)
            J = c0 * Mff + (1.0 + a_h) * K[free][:, free]
            if Cff is not None:
                J = J + (1.0 + a_h) * gamma / (beta * dt) * Cff
            du = spsolve(J.tocsc(), r_f)
            u[free] += du
            du_norm = float(np.linalg.norm(du))
            if res_ok and du_norm <= tolerance_delta_u * (1.0 + np.linalg.norm(u)):
                # the update is below tolerance and the residual was: take the corrected state
                a = c0 * (u - u_n) - c2 * v_n - c3 * a_n
                v = v_n + dt * ((1.0 - gamma) * a_n + gamma * a)
                Fi, _ = internal_state(u)
                Fi = np.asarray(Fi, dtype=np.float64).ravel()
                Fe, _ = external(t1, u)
                damp = C @ v if C is not None else 0.0
                ok = True
                break
        iters[k] = it
        rnorm[k] = r_norm
        if not ok:
            converged_all = False
            msg = f"Newton did not converge at step {k + 1} (t = {t1:.6g}), ||r|| = {r_norm:.3e}"
            _logger.warning(msg)
            messages.append(msg)
            U, V, A, energy = U[: k + 1], V[: k + 1], A[: k + 1], energy[: k + 1]
            t_grid = t_grid[: k + 1]
            iters, rnorm = iters[:k], rnorm[:k]
            break
        U[k + 1], V[k + 1], A[k + 1] = u, v, a
        du_step = u - u_n
        damp_vec = damp if C is not None else np.zeros(n)
        energy[k + 1, 0] = 0.5 * v @ (M @ v)
        energy[k + 1, 1] = energy[k, 1] + 0.5 * (Fi_n + Fi) @ du_step
        energy[k + 1, 2] = energy[k, 2] + 0.5 * (damp_n + damp_vec) @ du_step
        energy[k + 1, 3] = energy[k, 3] + 0.5 * (Fe_n + Fe) @ du_step
        Fi_n, Fe_n, damp_n = Fi, Fe, damp_vec
        steps_done = k + 1
        if after_step is not None:
            after_step(k + 1, u)
    energy[:, 4] = energy[:, 0] + energy[:, 1] + energy[:, 2] - energy[:, 3] - energy[0, 0]
    return NonlinearTransientResult(
        U=U, V=V, A=A, t_grid=t_grid, newton_iterations=iters, residual_norms=rnorm, energy=energy,
        converged=converged_all, steps_completed=steps_done, messages=messages,
    )
