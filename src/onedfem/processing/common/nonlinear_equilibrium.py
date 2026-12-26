from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np


@dataclass
class NonlinearEquilibriumIterationRecord:
    load_increment_index: int
    load_factor: float
    newton_iter: int
    norm_R_full: float
    norm_F_cond: float
    threshold: float
    norm_delta_u: float
    alpha: float
    residual_ok: bool


@dataclass
class NonlinearEquilibriumResult:
    U_global: np.ndarray
    delta_U_cond: Optional[np.ndarray]
    converged: bool
    iterations_used: int
    last_norm_F_cond: Optional[float]
    # True when the increment was accepted at the round-off floor (see ``newton_step_at_round_off``)
    round_off_floor: bool = False


# A Newton correction below this many machine epsilons of ``||U||`` cannot be resolved in
# double precision: the state no longer changes, whatever residual is left.
ROUND_OFF_STEP_EPS = 100.0


def newton_step_at_round_off(norm_du: float, norm_u: float) -> bool:
    """Whether a Newton correction is at the round-off level of the state ``U``.

    The internal force of a stiff mode (a large shear or axial stiffness ``K``) carries a
    rounding error of about ``eps ||K|| ||U||``, so the condensed residual cannot fall below
    that floor, however tight the residual tolerance. The correction it drives,
    ``K^-1 r``, is then about ``eps ||U||``: Newton has converged as far as double precision
    allows, and further iterations only move ``U`` in its last bits.
    """
    return bool(float(norm_du) <= ROUND_OFF_STEP_EPS * np.finfo(float).eps * float(norm_u))


def newton_condensed_residual_converged(
    norm_r_cond: float,
    atol: float,
    rtol: float | None,
    ref_scale: float,
) -> bool:
    rt = 0.0 if rtol is None else float(rtol)
    ref = max(float(ref_scale), np.finfo(float).eps)
    return bool(float(norm_r_cond) <= float(atol) + rt * ref)


def solve_newton_equilibrium(
    *,
    U_global: np.ndarray,
    F_ext_global: np.ndarray,
    load_factor: float,
    load_increment_index: int,
    newton_tol: float,
    newton_max_iter: int,
    newton_tol_delta_u: float,
    newton_relative_tol: float | None,
    newton_relative_reference: str,
    build_system: Callable[[np.ndarray], tuple[float, float, np.ndarray]],
    solve_condensed_step: Callable[[int, float], np.ndarray],
    reconstruct_delta: Callable[[np.ndarray], np.ndarray],
    condensed_residual_norm: Callable[[np.ndarray, np.ndarray], float],
    iteration_callback: Callable[[NonlinearEquilibriumIterationRecord], None],
    line_search_enabled: bool = False,
    line_search_shrink: float = 0.5,
    line_search_max_backtracks: int = 6,
) -> NonlinearEquilibriumResult:
    delta_U_cond = None
    newton_ref_residual = None
    newton_ref_external = None
    converged = False
    last_norm_F_cond: Optional[float] = None
    previous_norm_F_cond: Optional[float] = None
    round_off_floor = False
    iterations_used = 0

    for iteration in range(newton_max_iter):
        norm_R_full, norm_R_conv, _ = build_system(U_global)
        last_norm_F_cond = norm_R_conv
        if iteration == 0:
            newton_ref_residual = norm_R_conv
            newton_ref_external = float(np.linalg.norm(np.asarray(F_ext_global, dtype=np.float64).ravel()))

        ref_scale = (
            newton_ref_external if newton_relative_reference == "external_force" else newton_ref_residual
        )
        residual_ok = newton_condensed_residual_converged(
            norm_R_conv,
            newton_tol,
            newton_relative_tol,
            ref_scale,
        )

        delta_U_cond = solve_condensed_step(iteration + 1, float(load_factor))
        delta_U_global = reconstruct_delta(delta_U_cond)

        alpha = 1.0
        if line_search_enabled:
            best_norm = float("inf")
            best_alpha = 1.0
            for k in range(line_search_max_backtracks + 1):
                a = float(line_search_shrink ** k)
                if a < 1e-14:
                    break
                U_try = U_global + a * delta_U_global
                n_try = condensed_residual_norm(U_try, F_ext_global)
                if n_try < best_norm:
                    best_norm = n_try
                    best_alpha = a
            alpha = best_alpha

        U_global = U_global + alpha * delta_U_global
        norm_du = float(np.linalg.norm(alpha * delta_U_global))
        threshold = float(newton_tol)
        if newton_relative_tol is not None:
            rs = max(float(ref_scale), np.finfo(float).eps)
            threshold = float(newton_tol) + float(newton_relative_tol) * rs

        iterations_used = iteration + 1
        iteration_callback(
            NonlinearEquilibriumIterationRecord(
                load_increment_index=load_increment_index,
                load_factor=float(load_factor),
                newton_iter=iteration + 1,
                norm_R_full=float(norm_R_full),
                norm_F_cond=float(norm_R_conv),
                threshold=float(threshold),
                norm_delta_u=float(norm_du),
                alpha=float(alpha),
                residual_ok=bool(residual_ok),
            )
        )
        if residual_ok and norm_du < float(newton_tol_delta_u):
            converged = True
            break
        # Residual stalled above a tolerance it cannot reach: the correction is at round-off and
        # the residual has stopped falling (no more than halved since the last iteration).
        if (
            previous_norm_F_cond is not None
            and norm_R_conv >= 0.5 * previous_norm_F_cond
            and newton_step_at_round_off(norm_du, float(np.linalg.norm(U_global)))
        ):
            converged = True
            round_off_floor = True
            break
        previous_norm_F_cond = norm_R_conv

    return NonlinearEquilibriumResult(
        U_global=U_global,
        delta_U_cond=delta_U_cond,
        converged=converged,
        iterations_used=iterations_used,
        last_norm_F_cond=last_norm_F_cond,
        round_off_floor=round_off_floor,
    )


@dataclass
class ArcLengthSystem:
    """The condensed system at one state, for the arc-length step.

    ``K`` is the tangent stiffness, ``R`` the residual ``λ F_ref - F_int(U)`` and ``F_ref``
    the reference load, all on the free DOFs ``dofs`` (global numbering).
    """

    K: object
    R: np.ndarray
    F_ref: np.ndarray
    dofs: np.ndarray


@dataclass
class ArcLengthStepResult:
    """One arc-length increment: the converged state, or the last state tried."""

    U_global: np.ndarray
    load_factor: float
    converged: bool
    iterations_used: int
    last_norm_F_cond: Optional[float]
    radius: float
    predictor_load_factor: float
    cuts: int = 0


def _factorised_solve(K) -> Callable[[np.ndarray], np.ndarray]:
    """A direct solve with ``K``; past a limit point the tangent is indefinite, so no CG."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    if sp.issparse(K):
        lu = spla.splu(sp.csc_matrix(K, dtype=np.float64))
        return lambda b: lu.solve(np.asarray(b, dtype=np.float64))
    Kd = np.asarray(K, dtype=np.float64)
    import scipy.linalg as sla

    lu_piv = sla.lu_factor(Kd)
    return lambda b: sla.lu_solve(lu_piv, np.asarray(b, dtype=np.float64))


def _expand(dofs: np.ndarray, v: np.ndarray, n: int) -> np.ndarray:
    out = np.zeros(n, dtype=np.float64)
    out[np.asarray(dofs, dtype=np.int64)] = v
    return out


def arc_length_step(
    *,
    U_prev: np.ndarray,
    load_factor_prev: float,
    radius: float,
    psi: float,
    previous_increment: tuple[np.ndarray, float] | None,
    system: Callable[[np.ndarray, float], ArcLengthSystem],
    newton_tol: float,
    newton_relative_tol: float | None,
    newton_tol_delta_u: float,
    newton_max_iter: int,
    load_increment_index: int,
    iteration_callback: Callable[[NonlinearEquilibriumIterationRecord], None] | None = None,
) -> ArcLengthStepResult:
    """One increment of Crisfield's arc-length method with a bordered corrector.

    The increment ``(ΔU, Δλ)`` from the last converged state satisfies the constraint
    ``ΔUᵀΔU + ψ² Δλ² F_refᵀF_ref = Δl²`` (cylindrical when ``psi = 0``). The predictor runs
    along the tangent ``δu_t = K_T⁻¹ F_ref``; its sign follows the previous increment
    (``ΔU_prevᵀ δu_t + ψ² Δλ_prev F_refᵀF_ref``), and is positive on the first step. Each
    corrector iteration solves ``K_T δu_R = R`` and ``K_T δu_t = F_ref`` on one
    factorisation, sets ``δu = δu_R + δλ δu_t`` and takes ``δλ`` from the quadratic
    constraint, choosing the root whose increment turns least from the current one.

    Converged when the condensed residual is below ``newton_tol + newton_relative_tol
    ‖λ F_ref‖`` and the correction below ``newton_tol_delta_u``. A constraint with no real
    root, or no convergence in ``newton_max_iter`` iterations, returns ``converged=False``
    and the caller cuts the radius.

    Reference: M. A. Crisfield, *Non-linear Finite Element Analysis of Solids and
    Structures*, vol. 1, Wiley 1991, §9.3.
    """
    U_prev = np.asarray(U_prev, dtype=np.float64).ravel()
    n = U_prev.size
    lam_prev = float(load_factor_prev)
    dl = float(radius)
    psi2 = float(psi) ** 2

    sys0 = system(U_prev, lam_prev)
    fref = np.asarray(sys0.F_ref, dtype=np.float64).ravel()
    f2 = float(fref @ fref)
    if f2 <= 0.0:
        raise ValueError("arc length needs a non-zero reference load on the free DOFs")
    solve = _factorised_solve(sys0.K)
    du_t = _expand(sys0.dofs, solve(fref), n)
    sign = 1.0
    if previous_increment is not None:
        dU_old, dlam_old = previous_increment
        turn = float(np.asarray(dU_old).ravel() @ du_t) + psi2 * float(dlam_old) * f2
        sign = 1.0 if turn >= 0.0 else -1.0
    dlam = sign * dl / np.sqrt(float(du_t @ du_t) + psi2 * f2)
    dU = dlam * du_t
    predictor_lam = lam_prev + dlam

    last_norm: Optional[float] = None
    for it in range(1, int(newton_max_iter) + 1):
        lam = lam_prev + dlam
        st = system(U_prev + dU, lam)
        R = np.asarray(st.R, dtype=np.float64).ravel()
        fr = np.asarray(st.F_ref, dtype=np.float64).ravel()
        norm_R = float(np.linalg.norm(R))
        last_norm = norm_R
        threshold = float(newton_tol)
        if newton_relative_tol is not None:
            threshold += float(newton_relative_tol) * max(abs(lam) * float(np.linalg.norm(fr)), np.finfo(float).eps)
        solve = _factorised_solve(st.K)
        du_R = _expand(st.dofs, solve(R), n)
        du_t = _expand(st.dofs, solve(fr), n)
        a = dU + du_R
        c1 = float(du_t @ du_t) + psi2 * f2
        c2 = 2.0 * (float(du_t @ a) + psi2 * dlam * f2)
        c3 = float(a @ a) + psi2 * dlam ** 2 * f2 - dl ** 2
        disc = c2 * c2 - 4.0 * c1 * c3
        if disc < 0.0:
            return ArcLengthStepResult(U_prev + dU, lam, False, it, last_norm, dl, predictor_lam)
        roots = ((-c2 + np.sqrt(disc)) / (2.0 * c1), (-c2 - np.sqrt(disc)) / (2.0 * c1))

        def turn(d):
            new = a + d * du_t
            return float(dU @ new) + psi2 * dlam * (dlam + d) * f2

        dd = max(roots, key=turn)
        corr = du_R + dd * du_t
        dU = dU + corr
        dlam = dlam + dd
        norm_du = float(np.linalg.norm(corr))
        ok = norm_R <= threshold
        if iteration_callback is not None:
            iteration_callback(NonlinearEquilibriumIterationRecord(
                load_increment_index=load_increment_index, load_factor=float(lam_prev + dlam),
                newton_iter=it, norm_R_full=norm_R, norm_F_cond=norm_R, threshold=threshold,
                norm_delta_u=norm_du, alpha=1.0, residual_ok=bool(ok)))
        if ok and norm_du < float(newton_tol_delta_u):
            return ArcLengthStepResult(U_prev + dU, lam_prev + dlam, True, it, last_norm, dl, predictor_lam)
    return ArcLengthStepResult(U_prev + dU, lam_prev + dlam, False, int(newton_max_iter), last_norm, dl,
                               predictor_lam)
