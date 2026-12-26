# post_processing/sensitivity/strength_sensitivity.py
"""Layup sensitivities of ply strength: a KS aggregate of the exposures along the beam.

A ``strength`` response of ``layup_sensitivity.txt`` aggregates the ply exposures ``f_i`` at
the Gauss points of one element or of all of them (the points of ``ply_failure.csv``) by
the Kreisselmeier-Steinhauser function

    J = f_max + ln(sum_i exp(rho (f_i - f_max))) / rho,

a smooth upper bound of the largest exposure (by at most ``ln(n) / rho``). Its weights
``w_i = exp(rho (f_i - f_max)) / sum`` sum to one.

Forces and strains here are in the section provider's frame B. Each exposure is ``f_i = f(S_i F)``: the section provider's stress influence ``S_i`` at a
sampling point of the section times the section forces ``F = D psi`` at the Gauss point,
``psi = H U_e`` the element strains. A ply angle or thickness changes ``S_i`` and ``D``
(the section, at fixed forces: the provider's ``SectionStrength.derivative``) and the
displacements ``U`` (the beam: here). With ``g_i = d f_i / d sigma`` (the provider's
``SectionStrength.gradients``):

    dJ = sum_i w_i g_i . (dS_i F + S_i dD psi) + sum_i w_i g_i . S_i G dU_e,   G = D H.

The last term is a load on the beam, ``a = sum G^T S_i^T g_i w_i`` assembled over the
elements, so one adjoint solve ``K mu = a`` gives it as ``-mu^T dK U`` for every
parameter, as for a displacement response.

The section half (``dS_i``, ``g_i``) is the section provider's; the aggregation, the
force derivative and the adjoint belong to the beam, so they are here. Elements whose own
class declares ``layup_sensitivity = "section"`` (linear Timoshenko, straight or framed,
whose forces are ``D psi``); other elements are refused.

Public API
----------
StrengthAdjoint, strength_adjoint.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

_log = logging.getLogger(__name__)

#: relative gap to the runner-up failure mode below which a point counts as near a switch
NEAR_TIE = 1e-3


def _force_operator(el, xi: float, analysis) -> np.ndarray:
    """``G`` (6, n_dof): section forces at ``xi`` per element DOF (``F = G U_e``), in the
    section provider's frame B (``[F_X, F_Y, N, M_X, M_Y, M_Z]``)."""
    from onedfem.post_processing.sensitivity.layup_sensitivity import _refuse_layup_load
    from onedfem.post_processing.solid.element_recovery import element_section_state
    from onedfem.sections import B_FROM_BEAM

    _refuse_layup_load(el)
    n = len(el.assemble_global_dof_indices())
    G = np.zeros((6, n))
    for k in range(n):
        u = np.zeros(n)
        u[k] = 1.0
        F, _ = element_section_state(el, u, xi, analysis)
        G[:, k] = F
    return B_FROM_BEAM @ G


@dataclass
class _Point:
    element: int                       # position in the element list
    check: Any                         # SectionStrength
    F: np.ndarray                      # B section forces (6,)
    psi: np.ndarray                    # B section strains (6,)
    wg: np.ndarray                     # (m, 6): sum over criteria of w_ci g_ci


@dataclass
class StrengthAdjoint:
    """A ``strength`` response of a solved static job: its value ``J``, the adjoint load ``a``
    (global, ``K mu = a``) and what ``direct`` needs for each parameter."""

    J: float
    load: np.ndarray
    points: List[_Point]
    #: KS weight on points near a failure-mode switch (Hashin, Puck), where ``dJ`` is one-sided
    near_tie: float = 0.0
    _dS: Dict[Tuple[int, object], np.ndarray] = field(default_factory=dict)

    def direct(self, param, dD: Callable[[int], Optional[np.ndarray]]) -> float:
        """``sum_i w_i g_i . (dS_i F + S_i dD psi)`` for ``param``; ``dD(element)`` is the
        derivative of the element's section stiffness in B (the provider's ``SectionDerivative``;
        ``None``: unchanged)."""
        total = 0.0
        for p in self.points:
            key = (id(p.check), param)
            if key not in self._dS:
                self._dS[key] = p.check.influence_derivative(param)
            total += float(np.einsum("mj,mjk,k->", p.wg, self._dS[key], p.F))
            d = dD(p.element)
            if d is not None:
                total += float(np.einsum("mj,mjk,k->", p.wg, p.check.influence, d @ p.psi))
        return total


def strength_adjoint(response, elements: Sequence, sections: Sequence, checks: Dict[int, Any],
                     gauss_xi: Sequence[Sequence[float]], U: np.ndarray, n_dof: int) -> StrengthAdjoint:
    """The KS aggregate of ``response`` (``Response`` of type ``strength``) over the Gauss points
    ``gauss_xi[i]`` of ``elements[i]`` and its adjoint load.

    ``sections`` are the per-element section analyses (thin-walled or 2D), ``checks`` the
    ``{element_id: SectionStrength}`` of ``section_force_checks.section_strength_checks``.
    """
    from onedfem.sections import B_FROM_BEAM

    criteria = _criteria(response.dof)
    rho = float(response.rho)
    picked = [i for i, el in enumerate(elements)
              if (response.node_id is None or int(el.element_id) == int(response.node_id))
              and int(el.element_id) in checks]
    if not picked:
        raise ValueError(f"strength response {response.label}: no element with a ply check "
                         "(thin-walled or 2D section with strengths in ply_strength.txt)")
    raw = []   # (i, check, G, F, psi, {c: f}, {c: g})
    for i in picked:
        el = elements[i]
        _check_element(el)
        an = sections[i]
        check = checks[int(el.element_id)]
        U_e = U[el.assemble_global_dof_indices()]
        for xi in gauss_xi[i]:
            G = _force_operator(el, float(xi), an)
            F = G @ U_e
            psi = B_FROM_BEAM @ an.flexibility @ B_FROM_BEAM.T @ F    # the solver's flexibility is in beam axes
            _, ex, grad, gaps = check.gradients(F, criteria=criteria)
            raw.append((i, check, G, F, psi, ex, grad, gaps))
    fmax = max(float(max(ex[c].max() for c in criteria)) for *_, ex, _, _ in raw)
    Z = sum(float(sum(np.exp(rho * (ex[c] - fmax)).sum() for c in criteria)) for *_, ex, _, _ in raw)
    J = fmax + np.log(Z) / rho
    load = np.zeros(n_dof)
    points: List[_Point] = []
    tie = 0.0         # KS weight on points near a mode switch of a criterion with modes
    for i, check, G, F, psi, ex, grad, gaps in raw:
        for c, gap in gaps.items():
            if c in criteria:
                w = np.exp(rho * (ex[c] - fmax)) / Z
                tie += float(w[np.asarray(gap) < NEAR_TIE].sum())
        wg = sum((np.exp(rho * (ex[c] - fmax)) / Z)[:, None] * grad[c] for c in criteria)
        v = np.einsum("mji,mj->i", check.influence, wg)
        load[elements[i].assemble_global_dof_indices()] += G.T @ v
        points.append(_Point(i, check, F, psi, wg))
    if tie > 0.1:
        _log.warning("strength response %s: %.0f %% of its KS weight is on points within %g of a failure-mode "
                     "switch (%s); its derivative is one-sided there", response.label, 100.0 * tie, NEAR_TIE,
                     ", ".join(c for c in criteria if c in ("hashin", "puck")))
    return StrengthAdjoint(float(J), load, points, near_tie=tie)


def _criteria(name: str) -> Tuple[str, ...]:
    """The section provider's criteria a ``strength`` response named ``name`` aggregates."""
    from onedfem.sections import section_import

    if name == "exposure":
        return tuple(section_import("ply_failure", "DEFAULT_GRADIENT_CRITERIA"))
    if name == "exposure_all":
        return tuple(section_import("ply_failure", "GRADIENT_CRITERIA"))
    return (name,)


def _check_element(el) -> None:
    """Refuse an element whose section forces are not ``D psi``: only the types that declare
    ``layup_sensitivity = "section"`` on their own class (linear Timoshenko) qualify."""
    if type(el).__dict__.get("layup_sensitivity") != "section":
        raise NotImplementedError(f"strength responses need elements with section-linear layup sensitivities "
                                  f"(forces D psi); element {el.element_id} is {type(el).__name__}")
