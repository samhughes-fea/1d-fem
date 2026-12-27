# onedfem/post_processing/solid/element_recovery.py
"""3D stresses over a 2D-meshed section at a point of a beam element.

The element gives its section state at ``xi`` from its nodal displacements:

- **Euler-Bernoulli:** the classical section forces ``[N, M_y, M_z, T]`` from the element
  curvatures and the shear forces from beam equilibrium (``V_z = M_y'``, ``V_y = -M_z'``);
- **Timoshenko:** ``F = K psi`` from the element strains;
- **Benscoter:** the eight restrained-warping strains ``[psi6, d, psi']``;
- **mode basis** (``LinearGeneralisedModeBeamElement3D`` and its corotational version): the
  amplitudes ``[q'; q]`` of every field of the basis at the element's centre, the state its
  one-point stiffness rule sees, so warping restraint, distortion and decaying end fields are
  in the stresses. The state is constant in the element: ``q`` at another ``xi`` would put
  the linear rotation into the shear strain.

Under ``thermal_load.txt`` these are the elastic states (the free strains or amplitudes taken
off), and the residual stresses of the section's free beam are added to theirs. On a mode
basis this keeps them exact although the basis need not hold the free beam's own warping.

``SolidSectionAnalysis`` then gives the 3D strains and stresses over the section
(``PointStress``), with the forces varying along the beam as with no distributed load, so
the transverse shear and interlaminar stresses of the bending gradient are included.
Element strains are element-signed (``kappa_y = -theta_y'``) and are mapped to the
right-handed section convention with ``S = diag(1, -1, 1, 1, ...)``.

Public API
----------
element_section_state, element_recovery_state, element_section_stresses, element_interface_stresses.
"""

from __future__ import annotations

import dataclasses
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import numpy.typing as npt

from onedfem.post_processing.thin_walled import XI_RATE_STEP, beam_strains, element_kind, element_sign


def element_section_state(element, U_e: npt.ArrayLike, xi: float, analysis
                          ) -> Tuple[Optional[np.ndarray], Optional[np.ndarray]]:
    """``(forces, benscoter)`` at ``xi``: right-handed section forces (6,) for Euler-Bernoulli and
    Timoshenko elements, or right-handed Benscoter strains (8,) for Benscoter elements (the other
    entry ``None``)."""
    from onedfem.pre_processing.element_library.framed_element import local_state

    element, U, xi = local_state(element, np.asarray(U_e, dtype=np.float64), xi)
    kind = element_kind(element)
    if kind == "Timoshenko":
        return analysis.stiffness @ (element_sign(6) * beam_strains(element, U, xi)), None
    if kind == "EulerBernoulli":
        S = element_sign(6)

        def classical(x):
            return analysis.classical_stiffness @ (S * beam_strains(element, U, x))[[0, 1, 2, 5]]

        h = XI_RATE_STEP
        c = classical(xi)
        dc = (classical(xi + h) - classical(xi - h)) / (2 * h) * (2.0 / element.L)
        return np.array([c[0], c[1], c[2], -dc[2], dc[1], c[3]]), None
    if kind == "Benscoter":
        e = element.recovery_B(xi) @ U
        e[:6] -= element._E_0_voigt
        return None, element_sign(8) * e
    raise NotImplementedError(f"section stress recovery on 2D sections does not support {type(element).__name__}")


def element_recovery_state(element, U_e: npt.ArrayLike, xi: float, analysis) -> Dict[str, Any]:
    """The state at ``xi`` as keywords of ``SolidSectionAnalysis.point_stresses`` and
    ``interface_stresses``: ``forces``, ``benscoter``, or ``mode_basis`` with ``modes`` (2n,).
    Elastic part only (without the residual stresses of a thermal load)."""
    if getattr(element, "needs_mode_basis", False):
        from onedfem.pre_processing.element_library.framed_element import local_state

        el, U, _ = local_state(element, np.asarray(U_e, dtype=np.float64), xi)
        return {"mode_basis": el.mode_basis, "modes": el.strain_operator(0.0) @ U - el._E_0_voigt}
    forces, benscoter = element_section_state(element, U_e, xi, analysis)
    return {"forces": forces} if benscoter is None else {"benscoter": benscoter}


def element_section_stresses(element, U_e: npt.ArrayLike, xi: float, analysis) -> List:
    """``PointStress`` at every quadrature point of the section at ``xi`` of an element."""
    state = element_recovery_state(element, U_e, xi, analysis)      # refuses an unknown element first
    pts = analysis.point_stresses(**state)
    load = getattr(element, "thermal_load", None)
    return pts if load is None else [_superpose(p, r) for p, r in zip(pts, load.residual_points)]


def element_interface_stresses(element, U_e: npt.ArrayLike, xi: float, analysis) -> List[tuple]:
    """``(below, above, y, z, [sigma_nn, tau_sn, tau_xn])`` on every ply interface at ``xi``
    (``SolidSectionAnalysis.interface_stresses``)."""
    rows = analysis.interface_stresses(**element_recovery_state(element, U_e, xi, analysis))
    load = getattr(element, "thermal_load", None)
    return rows if load is None else [(*a[:4], np.asarray(a[4]) + np.asarray(b[4]))
                                      for a, b in zip(rows, load.residual_interfaces)]


def _superpose(p, r):
    """``PointStress`` ``p`` with the strains and stresses of ``r`` at the same point added."""
    return dataclasses.replace(p, **{f.name: getattr(p, f.name) + getattr(r, f.name)
                                     for f in dataclasses.fields(p) if isinstance(getattr(p, f.name), np.ndarray)})
