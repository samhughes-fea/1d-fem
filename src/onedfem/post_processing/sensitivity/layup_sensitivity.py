# post_processing/sensitivity/layup_sensitivity.py
"""Sensitivities of beam responses to ply angles and thicknesses (``layup_sensitivity.txt``).

The section derivatives are exact (``thin_walled.layup_sensitivity``, and
``solid.layup_sensitivity`` for sections meshed in 2D: ply angles on any mesh with ply tags,
ply thicknesses on meshes that know how their nodes move with each ply, the ones
``[Section_Mesh_2D]`` in ``section_geometry.txt`` makes). The element
derivatives ``dK_e`` and ``dM_e`` are the element's own matrices formed with the derivative
section, which is exact because the Timoshenko and Benscoter elements are linear in the
section's stiffness (6 x 6, or the Benscoter 8 x 8), its mass and its warping inertia. The global responses then follow from the solved job:

- **static:** ``K U = F`` with ``F`` independent of the layup, so for ``J = g^T U``
  (a displacement) ``dJ/dp = -lambda^T dK U`` with ``K lambda = g`` on the free DOFs (the
  adjoint), and the compliance ``F^T U`` has ``dC/dp = -U^T dK U``;
- **static strength** (``strength`` responses): a KS aggregate of the ply exposures; the
  section part at fixed forces comes from the provider and the force part by one adjoint
  solve (``strength_sensitivity``);
- **eigen:** ``d(omega^2) = phi^T (dK - omega^2 dM) phi / phi^T M phi`` for each mode (simple
  eigenvalues), and ``df = d(omega^2) / (8 pi^2 f)``.
- **linear buckling:** ``(K + lambda K_g(U_0)) phi = 0`` with the prestress ``K U_0 = F``, so
  ``d lambda = -phi^T (dK + lambda dK_g) phi / phi^T K_g phi``. ``K_g`` changes with the
  section at fixed ``U_0`` (its forces ``D e`` and second-order terms ``H``: the element's
  ``K_g`` formed with ``dD`` and with ``dH``) and through ``U_0``: ``K_g`` is linear in
  ``U_0``, so ``phi^T K_g(dU_0) phi = g^T dU_0`` with ``g_i = phi^T K_g(e_i) phi``, and one
  adjoint solve ``K mu = g`` gives ``g^T dU_0 = -mu^T dK U_0``. Timoshenko and GBT elements
  (for GBT, ``K_g`` is linear in the section's geometric tensors alone).

GBT elements (``LinearGBTBeamElement3D``) are linear in the GBT section matrices, which are
integrals of the cross-section modes against the wall laws. The modes change with the
layup too: the derivatives of the distortional and warping modes are taken in the
directions that change their spans (``thin_walled.layup_sensitivity.gbt_section_derivative``),
which is all a beam with one section sees, so the result is exact for such beams. Beams
whose GBT elements have several sections (aligned mode bases) are refused.

``write_layup_sensitivity`` writes ``secondary_results/sensitivity/layup_sensitivity.csv``
with one row per parameter and response: the parameter value, the response, its derivative
(per degree or per metre) and, for thicknesses, the logarithmic derivative ``(t / J) dJ/dt``.
The products are formed element by element (``lambda_e^T dK_e U_e``), so no global
derivative matrix is assembled.

Public API
----------
LAYUP_SENSITIVITY_COLUMNS, element_derivatives, layup_sensitivities, write_layup_sensitivity.
"""

from __future__ import annotations

import csv
import dataclasses
import os
import warnings
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

from onedfem.pre_processing import LAYUP_SENSITIVITY_FILE, Response, parse_layup_sensitivity_file
from onedfem.sections import ELEMENT_SIGN, from_provider, section_import, to_provider

__all__ = ["LAYUP_SENSITIVITY_COLUMNS", "element_derivatives", "layup_sensitivities", "write_layup_sensitivity"]

LAYUP_SENSITIVITY_COLUMNS = ("parameter", "laminate_id", "ply", "kind", "value", "response", "response_value",
                             "derivative", "relative_derivative")

# Which element types take layup sensitivities, and how, is declared on each element class
# (``Element1DBase.layup_sensitivity`` and ``layup_buckling_sensitivity``, own class only):
# "section" for types whose stiffness and mass are linear in the section's 6 x 6 stiffness
# and mass, "benscoter" for the Benscoter beam, "gbt" for the GBT section matrices.


def _kind(el) -> Optional[str]:
    """How element ``el`` is differentiated (its own class's ``layup_sensitivity``), or ``None``."""
    return type(el).__dict__.get("layup_sensitivity")


def _buckling_ok(el) -> bool:
    return bool(type(el).__dict__.get("layup_buckling_sensitivity", False))


def _supported(capability: str = "layup_sensitivity") -> List[str]:
    """Registered type names that declare ``capability`` on their own class."""
    from onedfem.pre_processing import ElementFactory

    return [t for t in sorted(ElementFactory.ELEMENT_CLASS_MAP) if ElementFactory.capability(t, capability, None, own=True)]


def _solid_taper(taper) -> bool:
    """Whether ``taper`` is differentiated by the provider for a 2D section: a coupling that keeps
    its two meshes (``[Section_Taper_2D]``), or one with its rates in the mesh's ply numbering
    (``[Section_Taper_Ply_Rate]``, a blade cut's; contract 3.2)."""
    return taper is not None and (getattr(taper, "source", None) is not None
                                  or getattr(taper, "ply_rates", None) is not None)


def _refuse_layup_load(el) -> None:
    """Refuse an element with a thermal, moisture or section load: its load changes with the layup too."""
    if getattr(el, "_section_line", None) is not None or getattr(el, "_section_ends", None):
        raise NotImplementedError(f"element {el.element_id}: layup sensitivities under section_load.txt are not available")
    if getattr(el, "thermal_load", None) is not None:
        raise NotImplementedError(f"element {el.element_id}: layup sensitivities under thermal or moisture loads "
                                  "(thermal_load.txt) are not available")


def _check_element(el, taper=None) -> None:
    """Refuse element ``el`` (with its ``SectionTaper`` ``taper``, if any) where its derivative is unknown."""
    name = type(el).__name__
    if _kind(el) is None:
        raise NotImplementedError(
            f"layup sensitivities need {', '.join(_supported())} elements; element {el.element_id} is {name}")
    _refuse_layup_load(el)
    sa = getattr(el, "_assigned_section_analysis", None)
    if _kind(el) == "gbt":
        if _curved(el) or np.any(getattr(el, "_E_0_voigt", 0.0)):
            raise NotImplementedError(f"element {el.element_id}: layup sensitivities of GBT elements need straight "
                                      "elements without precurvature or pretwist")
        if getattr(el, "_gbt_taper", False):
            raise NotImplementedError(f"element {el.element_id}: layup sensitivities of a GBT section that changes "
                                      "shape along the element ([Section_Taper_GBT]) are not available")
        if getattr(el, "_gbt_null_warping", 0):
            raise NotImplementedError(f"element {el.element_id}: layup sensitivities of a GBT section with fewer "
                                      "Saint-Venant warping fields than its neighbours (a circular section "
                                      "beside another) are not available")
        if sa is not None and getattr(sa, "source", "") == "solid":
            raise NotImplementedError(f"element {el.element_id}: layup sensitivities of GBT elements need "
                                      "thin-walled sections")
    if sa is None or not getattr(sa, "tapered", False) or _solid_taper(taper):
        return
    if getattr(sa, "source", "") == "solid" and getattr(sa, "taper_parts", None) is None:
        raise NotImplementedError(f"element {el.element_id}: layup sensitivities of a tapered 2D section need its "
                                  "taper from two 2D meshes ([Section_Taper_2D] in section_taper.txt) or split by "
                                  "laminate ([Section_Taper_Laminate]); a [Section_Taper] row alone gives only its "
                                  "numbers, whose derivative is unknown")
    if getattr(sa, "taper_parts", None) is None:
        raise NotImplementedError(f"element {el.element_id}: layup sensitivities of a tapered element need its "
                                  "taper split by laminate ([Section_Taper_Laminate] in section_taper.txt)")


def _split_taper_2d(el, an, taper) -> bool:
    """Whether element ``el`` has a 2D section ``an`` tapered by a coupling split by laminate
    (``[Section_Taper_Laminate]``), not one from two meshes."""
    sa = getattr(el, "_assigned_section_analysis", None)
    return (an is not None and _is_solid(an) and getattr(sa, "tapered", False) and not _solid_taper(taper)
            and getattr(sa, "taper_parts", None) is not None)


def _check_split_taper_2d(el, an, taper, laminates) -> None:
    """A 2D section tapered by a split coupling needs the laminates of its ply tags, and the
    split's laminate ids must be theirs: the taper's derivative is ``dA_l`` of the tagged
    laminate ``l`` times its share."""
    if not _split_taper_2d(el, an, taper):
        return
    parts = set(el._assigned_section_analysis.taper_parts)
    tags = {int(t[0]) for t in (an.mesh.plies or ()) if t is not None}
    if laminates is None:
        raise NotImplementedError(f"element {el.element_id}: layup sensitivities of a 2D section tapered by "
                                  "[Section_Taper_Laminate] need laminate.txt, the laminates of its ply tags")
    missing = sorted((parts | tags) - set(laminates))
    if missing or not parts <= tags:
        raise NotImplementedError(f"element {el.element_id}: the taper of its 2D section is split by laminates "
                                  f"{sorted(parts)}, but its mesh tags plies of laminates {sorted(tags)} "
                                  f"(laminate.txt has {sorted(laminates)}); the split must use the mesh's "
                                  "laminates (a blade cut's taper is split by wall stack: give its taper from "
                                  "two 2D meshes, [Section_Taper_2D])")


def _curved(el) -> bool:
    return bool(getattr(el, "_frame_mesh", False)) and getattr(el, "_frame_arc", None) is not None


class _Swapped:
    """``el`` with ``d_section`` as its assigned section (and no pretwisted copy of the old one)."""

    def __init__(self, el, d_section):
        self.el, self.d = el, d_section

    def __enter__(self):
        el = self.el
        self.saved = (el._assigned_section_analysis, el.logger_operator,
                      el.__dict__.pop("_pretwisted_section_analysis", None))
        el._assigned_section_analysis = self.d
        el.logger_operator = None
        self.gbt = None
        if "_D_gbt" in el.__dict__:                 # GBT elements keep their matrices from __init__
            self.gbt = (el._D_gbt, el._M_gbt, el.__dict__.pop("_gbt_geometric_cache", None))
            el._D_gbt, el._M_gbt = el.section_analysis.gbt_matrices(el.n_modes, el.n_shear)
        return el

    def __exit__(self, *exc):
        el = self.el
        el.__dict__.pop("_pretwisted_section_analysis", None)
        el._assigned_section_analysis, el.logger_operator, pre = self.saved
        if pre is not None:
            el._pretwisted_section_analysis = pre
        if self.gbt is not None:
            el.__dict__.pop("_gbt_geometric_cache", None)
            el._D_gbt, el._M_gbt, cache = self.gbt
            if cache is not None:
                el._gbt_geometric_cache = cache
        return False


def element_derivatives(el, d_section, mass: bool = False, taper=None) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    """``dK_e`` (and ``dM_e``) of element ``el`` for the derivative section ``d_section``.

    The element forms its own matrices with the derivative section in place of its own; a
    pretwisted element's helical coupling (``with_pretwist``) is linear in the section, so it
    is formed the same way. A curved element is a chain of straight sub-elements condensed by
    their static shapes ``Phi``: ``K = Phi^T K_c Phi`` is stationary in ``Phi``, so
    ``dK = Phi^T dK_c Phi``, while its mass takes the change of the shapes too,
    ``dPhi_i = -K_ii^-1 (dK_c Phi)_i``. ``taper`` is the element's ``SectionTaper``, if it has one.
    """
    _check_element(el, taper)
    if _curved(el):
        return _curved_derivatives(el, d_section, mass)
    with _Swapped(el, d_section) as e:
        dK = e.element_stiffness_matrix().K_e
        dM = e.element_mass_matrix().M_e if mass else None
    return dK, dM


def _curved_derivatives(el, d_section, mass: bool):
    from onedfem.pre_processing import chain

    c = chain(el)
    with _Swapped(c.sub, d_section) as sub:
        dK_sub = np.asarray(sub.element_stiffness_matrix().K_e, dtype=np.float64)
        dM_sub = np.asarray(sub.element_mass_matrix().M_e, dtype=np.float64) if mass else None
    n = (c.m + 1) * c.dpn

    def chain_matrix(A):
        out = np.zeros((n, n))
        for T, g in zip(c.T, c.maps):
            out[np.ix_(g, g)] += T.T @ A @ T
        return out

    dKc = chain_matrix(dK_sub)
    dK = c.Phi.T @ dKc @ c.Phi
    if not mass:
        return 0.5 * (dK + dK.T), None
    Kc = chain_matrix(c.K_sub)
    Mc = chain_matrix(np.asarray(c.sub.element_mass_matrix().M_e, dtype=np.float64))
    dPhi = np.zeros_like(c.Phi)
    if c.i.size:
        dPhi[c.i] = -np.linalg.solve(Kc[np.ix_(c.i, c.i)], (dKc @ c.Phi)[c.i])
    dM = c.Phi.T @ chain_matrix(dM_sub) @ c.Phi + dPhi.T @ Mc @ c.Phi + c.Phi.T @ Mc @ dPhi
    return 0.5 * (dK + dK.T), 0.5 * (dM + dM.T)


def element_geometric_derivative(el, d_section, U_e) -> np.ndarray:
    """The element's geometric stiffness about ``U_e`` formed with the section ``d_section``."""
    with _Swapped(el, d_section) as e:
        return e.linear_geometric_stiffness_matrix(U_e)


def _geometric_gradient(el, phi_e) -> np.ndarray:
    """``g_k = phi_e^T K_g(e_k) phi_e`` over the element DOFs (``K_g`` is linear in ``U_e``)."""
    n = el._n_dof
    g = np.zeros(n)
    for k in range(n):
        e = np.zeros(n)
        e[k] = 1.0
        g[k] = phi_e @ el.linear_geometric_stiffness_matrix(e) @ phi_e
    return g


def layup_sensitivities(elements, thin_walled, params: Sequence[LayupParameter], *, K, U=None, F=None,
                        fixed_dofs=(), M=None, frequencies_hz=None, mode_shapes=None,
                        responses: Sequence[Response] = (), dof_index=None, load_factors=None,
                        prestress=None, laminates=None, tapers=None, strength=None) -> List[dict]:
    """Rows of ``LAYUP_SENSITIVITY_COLUMNS`` for a solved static (``U``, ``F``), eigen
    (``M``, ``frequencies_hz``, ``mode_shapes``) or linear buckling (``load_factors``,
    ``mode_shapes``, ``prestress`` ``U_0``, ``fixed_dofs``) job.

    ``thin_walled`` is the per-element ``ThinWalledSectionAnalysis`` or ``SolidSectionAnalysis``
    (``None`` where the element has neither); ``dof_index(node_id, dof)`` maps a response DOF to
    its global index. ``laminates`` (``{laminate_id: WallLaminate}``, from ``laminate.txt``)
    gives the ply thicknesses of parameters that only 2D sections use. ``tapers`` is the
    per-element ``SectionTaper`` (``None`` where the element has none): a 2D section's taper
    from two meshes (``[Section_Taper_2D]``) is differentiated through them
    (``solid_section_derivative(taper=)``); a thin-walled one by its split by laminate.
    ``strength`` is ``(checks, gauss_xi)`` for ``strength`` responses of a static job:
    ``{element_id: SectionStrength}`` and the Gauss points of each element
    (``strength_sensitivity``).
    """
    section_analysis_derivative = section_import("thin_walled", "section_analysis_derivative")
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    K = sp.csr_matrix(K)
    n = K.shape[0]
    buckling = load_factors is not None
    eigen = mode_shapes is not None and not buckling
    tapers = tuple(tapers) if tapers is not None else (None,) * len(elements)
    for p in params:
        _check_thickness_velocities(thin_walled, p, tapers)
    _warn_pressed_thickness(thin_walled, params)
    for el, taper in zip(elements, tapers):
        _check_element(el, taper)
    for el, tw, taper in zip(elements, thin_walled, tapers):
        _check_split_taper_2d(el, tw, taper, laminates)
        if buckling and (not _buckling_ok(el) or _curved(el)):
            raise NotImplementedError(f"buckling-load sensitivities need straight {', '.join(_supported('layup_buckling_sensitivity'))} elements; "
                                      f"element {el.element_id} is {type(el).__name__}"
                                      + (", curved or pretwisted" if _curved(el) else ""))
    cache: Dict[Tuple[int, LayupParameter], object] = {}
    modes_cache: Dict[int, object] = {}
    gbt_sections = {id(tw) for el, tw in zip(elements, thin_walled) if _kind(el) == "gbt" and tw is not None}
    if len(gbt_sections) > 1:
        raise NotImplementedError("layup sensitivities of GBT elements need one section along the beam (the "
                                  "alignment of several sections' mode bases is not differentiated)")
    rows: List[dict] = []

    dofs = [el.assemble_global_dof_indices() for el in elements]
    if buckling:
        U0 = np.asarray(prestress, dtype=float).ravel()
        Phi = np.asarray(mode_shapes, dtype=float)
        if Phi.ndim == 1:
            Phi = Phi[:, None]
        lams = np.atleast_1d(np.asarray(load_factors, dtype=float))
        fixed = np.unique(np.asarray(fixed_dofs, dtype=int))
        free = np.setdiff1d(np.arange(n), fixed)
        lu = spla.splu(sp.csc_matrix(K[free][:, free]))
        modes = {}
        for r in responses:
            if r.type != "buckling":
                continue
            k = r.mode - 1
            if k >= Phi.shape[1]:
                raise ValueError(f"asked for buckling mode {r.mode}; the job has {Phi.shape[1]}")
            phi = Phi[:, k].copy()
            phi[fixed] = 0.0
            g = np.zeros(n)
            kg = 0.0
            for el, d in zip(elements, dofs):
                g[d] += _geometric_gradient(el, phi[d])
                kg += float(phi[d] @ el.linear_geometric_stiffness_matrix(U0[d]) @ phi[d])
            mu = np.zeros(n)
            mu[free] = lu.solve(g[free])
            modes[r] = (float(lams[k]), phi, mu, kg)
    elif not eigen:
        U = np.asarray(U, dtype=float).ravel()
        F = np.asarray(F, dtype=float).ravel()
        fixed = np.unique(np.asarray(fixed_dofs, dtype=int))
        free = np.setdiff1d(np.arange(n), fixed)
        lu = spla.splu(sp.csc_matrix(K[free][:, free]))
        adj: Dict[Response, tuple] = {}
        for r in responses:
            if r.type == "displacement":
                g = np.zeros(n)
                g[dof_index(r.node_id, r.dof)] = 1.0
                lam = np.zeros(n)
                lam[free] = lu.solve(g[free])
                adj[r] = (float(U[dof_index(r.node_id, r.dof)]), lam)
            elif r.type == "compliance":
                adj[r] = (float(F @ U), U)                # self-adjoint: dC = -U^T dK U
            elif r.type == "strength":
                from onedfem.post_processing.sensitivity.strength_sensitivity import strength_adjoint

                if strength is None:
                    raise ValueError("strength responses need ply_strength.txt (the plies' strengths)")
                # tapered elements: the ply check recovers its forces with the section's own
                # (prismatic) stiffness, F = D psi, so the same split holds; the taper enters
                # through the displacements (dK carries its derivative)
                checks, gauss_xi = strength
                ks = strength_adjoint(r, elements, thin_walled, checks, gauss_xi, U, n)
                mu = np.zeros(n)
                mu[free] = lu.solve(ks.load[free])
                adj[r] = (ks.J, mu, ks)
    else:
        Phi = np.asarray(mode_shapes, dtype=float)
        if Phi.ndim == 1:
            Phi = Phi[:, None]
        f = np.atleast_1d(np.asarray(frequencies_hz, dtype=float))

    def form(A_e, x, y):
        return sum(float(x[g] @ A @ y[g]) for g, A in zip(dofs, A_e))

    for p in params:
        dKe, dMe, dGe = [], [], []
        dDe: List[Optional[np.ndarray]] = []      # d stiffness per element, frame B (strength responses)
        for el, tw, taper in zip(elements, thin_walled, tapers):
            # 2D: by the provider (two meshes, or ply rates); thin-walled: by taper_parts
            taper = taper if _solid_taper(taper) and _is_solid(tw) else None
            if tw is None:
                dKe.append(np.zeros((el._n_dof, el._n_dof)))
                dMe.append(np.zeros((el._n_dof, el._n_dof)))
                dGe.append((None, None, None))
                dDe.append(None)
                continue
            bens = _kind(el) == "benscoter"
            gbt = _kind(el) == "gbt"
            sa = el.section_analysis
            key = (id(tw), p, bens, (sa.gbt_modes, sa.gbt_shear_modes) if gbt else None, id(taper))
            if key not in cache:
                d = _section_derivative(tw, p, benscoter=bens, geometric=buckling, taper=taper,
                                        laminates=laminates if _split_taper_2d(el, tw, taper) else None)
                if gbt:
                    d = dataclasses.replace(d, **_gbt_derivative(modes_cache, tw, d, sa))
                cache[key] = d
            dDe.append(np.asarray(cache[key].stiffness))          # frame B, as the strength checks take it
            dd = from_provider(section_analysis_derivative(to_provider(sa), cache[key]))
            dsa = element_section_derivative(sa, dd)
            a, b = element_derivatives(el, dsa, mass=eigen, taper=taper)
            dKe.append(a)
            dMe.append(b)
            if buckling:
                # GBT: K_g is linear in the GBT geometric tensors alone (in dsa)
                dH = None if gbt else dataclasses.replace(
                    el.section_analysis, geometric_terms=dd.geometric_terms @ ELEMENT_SIGN)
                dGe.append((el, dsa, dH))
        value = _parameter_value(thin_walled, p, laminates)
        if buckling:
            for r, (lam, phi, mu, kg) in modes.items():
                num = form(dKe, phi, phi) - lam * form(dKe, mu, U0)
                for (el, dsa, dH), d in zip(dGe, dofs):
                    if el is None:
                        continue
                    u0 = U0[d]
                    dKg = element_geometric_derivative(el, dsa, u0)
                    if dH is not None:
                        dKg = dKg + element_geometric_derivative(el, dH, u0)
                    num += lam * float(phi[d] @ dKg @ phi[d])
                rows.append(_row(p, value, r, lam, -num / kg))
        elif not eigen:
            for r, got in adj.items():
                if r.type == "strength":
                    J, mu, ks = got
                    rows.append(_row(p, value, r, J, ks.direct(p, dDe.__getitem__) - form(dKe, mu, U)))
                    continue
                J, lam = got
                rows.append(_row(p, value, r, J, -form(dKe, lam, U)))
        else:
            for r in responses:
                if r.type != "frequency":
                    continue
                k = r.mode - 1
                if k >= Phi.shape[1]:
                    raise ValueError(f"asked for mode {r.mode}; the job has {Phi.shape[1]}")
                phi = Phi[:, k]
                w2 = (2 * np.pi * f[k]) ** 2
                dw2 = (form(dKe, phi, phi) - w2 * form(dMe, phi, phi)) / float(phi @ np.asarray(M @ phi).ravel())
                rows.append(_row(p, value, r, float(f[k]), dw2 / (8 * np.pi**2 * f[k])))
    return rows


def element_section_derivative(sa, dd):
    """A section like the element's ``sa`` (element frame) whose stiffness and mass matrix are the
    provider's derivative ``dd`` (``section_analysis_derivative``, in the beam axes:
    ``from_provider``), re-signed.

    Elements whose stiffness and mass are linear in the section's matrices (the Timoshenko,
    Benscoter and GBT families) form their own derivatives from it (``element_derivatives``).
    Its taper is already in ``dd.stiffness``, so it is marked untapered; the second-order
    terms stay the section's own (their derivative is a separate section, ``dH``).
    """
    s6 = np.diag(ELEMENT_SIGN)
    s4 = s6[[0, 1, 2, 5]]
    dM = np.array(dd.mass_matrix, dtype=np.float64, copy=True)

    class _Derivative(type(sa)):
        # a closure, so copies made by dataclasses.replace (pretwist, curvature) keep it
        def mass_matrix(self):
            return dM.copy()

    kw = {f.name: getattr(sa, f.name) for f in dataclasses.fields(sa) if f.init}
    kw["stiffness"] = s6[:, None] * dd.stiffness * s6[None, :]
    kw["classical_stiffness"] = s4[:, None] * dd.classical_stiffness * s4[None, :]
    kw["tapered"], kw["taper_parts"] = False, None
    if dd.axial_points is not None:
        kw["axial_points"] = dd.axial_points
    if dd.benscoter_stiffness is not None:
        s8 = np.r_[s6, 1.0, 1.0]
        kw["benscoter_stiffness"] = s8[:, None] * dd.benscoter_stiffness * s8[None, :]
    kw["warping_inertia"] = float(dd.warping_inertia) if dd.benscoter_stiffness is not None else 0.0
    if dd.gbt_stiffness is not None:
        sg = np.ones(dd.gbt_stiffness.shape[0])
        sg[1] = -1.0
        kw["gbt_stiffness"] = sg[:, None] * dd.gbt_stiffness * sg[None, :]
        kw["gbt_mass"] = np.array(dd.gbt_mass, dtype=np.float64, copy=True)
        kw["gbt_geometric"] = tuple(T * sg for T in dd.gbt_geometric)
    return _Derivative(**kw)


def _gbt_derivative(modes_cache, tw, d, sa) -> dict:
    """The ``SectionDerivative`` GBT fields for section ``tw`` in the layout of ``sa``."""
    CrossSectionModes = section_import("thin_walled", "CrossSectionModes")
    gbt_section_derivative = section_import("thin_walled", "gbt_section_derivative")

    if id(tw) not in modes_cache:
        modes_cache[id(tw)] = CrossSectionModes(tw)
    dK, dM, dG = gbt_section_derivative(modes_cache[id(tw)], d, sa.gbt_modes, sa.gbt_shear_modes)
    return {"gbt_stiffness": dK, "gbt_mass": dM, "gbt_geometric": dG}


def _is_solid(an) -> bool:
    return hasattr(an, "mesh")


def _section_derivative(an, p: LayupParameter, benscoter: bool, geometric: bool, taper=None, laminates=None):
    """``section_derivative`` of a thin-walled section, ``solid_section_derivative`` of a 2D one,
    with the derivative of ``taper`` (a ``SectionTaper``) when given. ``laminates`` gives a 2D
    section the laminates of its ply tags, for a taper split by laminate (contract 3.1)."""
    section_derivative = section_import("thin_walled", "section_derivative")
    if _is_solid(an):
        solid_section_derivative = section_import("solid", "solid_section_derivative")

        if laminates is not None:
            return solid_section_derivative(an, p, benscoter=benscoter, geometric=geometric, taper=taper,
                                            laminates=laminates)
        return solid_section_derivative(an, p, benscoter=benscoter, geometric=geometric, taper=taper)
    return section_derivative(an, p, benscoter=benscoter, geometric=geometric, taper=taper)


def _uses(an, p: LayupParameter) -> bool:
    """Whether 2D section ``an`` has elements of the ply of ``p``."""
    return any(t is not None and tuple(t) == (p.laminate_id, p.ply) for t in (an.mesh.plies or ()))


def _pressed_plies(mesh) -> Set[Tuple[int, int]]:
    """The ``(laminate_id, ply)`` tags of the wall stacks of 2D section ``mesh`` that lie face to
    face with another wall, as a blade's skins do where they close at the trailing edge.

    Two elements of different columns (``SectionMesh.stations``) share an edge there that runs
    along both walls. Neighbouring columns of a wall share an edge across it, and a web's foot
    meets the skin with its own end, so neither counts. A mesh without stations gives every
    ply its velocities move."""
    if mesh.velocities is None or mesh.plies is None:
        return set()
    if mesh.stations is None:
        return {(int(a), int(b)) for a, b in mesh.velocities}
    along: Dict[Tuple[int, int], Set[int]] = {}
    for e, (nodes, kind, station) in enumerate(zip(mesh.elements, mesh.kinds, mesh.stations)):
        if station is None or mesh.plies[e] is None:
            continue
        alpha = np.radians(float(mesh.alpha[e]))
        tangent = np.array([np.cos(alpha), np.sin(alpha)])
        corners = [int(k) for k in nodes[:4 if kind.upper().startswith("Q") else 3]]
        for a, b in zip(corners, corners[1:] + corners[:1]):
            d = mesh.nodes[b] - mesh.nodes[a]
            if abs(float(d @ tangent)) > np.sqrt(0.5) * float(np.hypot(*d)):
                along.setdefault((min(a, b), max(a, b)), set()).add(int(station))
    pressed = {s for stations in along.values() if len(stations) > 1 for s in stations}
    return {(int(t[0]), int(t[1])) for t, s in zip(mesh.plies, mesh.stations) if t is not None and s in pressed}


def _warn_pressed_thickness(sections: Sequence, params: Sequence[LayupParameter]) -> None:
    """Warn of each thickness in ``params`` whose ply is pressed against another wall on a 2D
    section (bug PP-004). To be removed when the pinned geometry kernel's thickness velocities
    follow the pressed walls."""
    thickness = [p for p in params if p.kind == "thickness"]
    if not thickness:
        return
    meshes = {id(an.mesh): an.mesh for an in sections if an is not None and _is_solid(an)}
    found: Dict[str, Set[int]] = {}
    for m in meshes.values():
        pressed = _pressed_plies(m)
        for p in thickness:
            if (p.laminate_id, p.ply) in pressed:
                found.setdefault(p.label, set()).add(int(m.section_id))
    if found:
        ids = sorted(set().union(*found.values()))
        warnings.warn(
            f"{', '.join(found)}: these ply-thickness derivatives are wrong on section(s) {', '.join(map(str, ids))}, "
            "whose walls are pressed together (a blade's skins at the trailing edge): the 2D mesh's node "
            "velocities do not follow the pressed walls as the ply thickens. Build the section again with the "
            "changed thickness and take the difference instead (bug PP-004, "
            "https://github.com/samhughes-fea/1d-fem/issues/357)", UserWarning, stacklevel=2)


def _check_thickness_velocities(sections, p: LayupParameter, tapers=()) -> None:
    """Refuse a thickness ``p`` on a 2D mesh that does not say how its nodes move with it
    (the elements' sections and the two meshes of each 2D taper)."""
    if p.kind != "thickness":
        return
    tag = (p.laminate_id, p.ply)
    for taper in tapers:
        if taper is None or getattr(taper, "source", None) is None:
            continue
        for m in taper.source[:2]:
            if m.velocities is None and any(t is not None and tuple(t) == tag for t in (m.plies or ())):
                raise NotImplementedError(
                    f"{p.label}: section {m.section_id}, one end of a [Section_Taper_2D] row, is meshed in 2D "
                    "without node velocities, so the taper's ply-thickness derivative is unknown; mesh it with "
                    "[Section_Mesh_2D] in section_geometry.txt (or write it with its velocities)")
    for an in sections:
        if an is not None and _is_solid(an) and _uses(an, p) and an.mesh.velocities is None:
            sid = an.mesh.section_id
            raise NotImplementedError(
                f"{p.label}: section {sid} is meshed in 2D without node velocities (its section_mesh_2d.txt has "
                "no [Section_Node_Velocity] block), so it takes ply-angle sensitivities only; mesh it from its "
                "walls with [Section_Mesh_2D] in section_geometry.txt, or write the file with the provider's "
                "write_section_mesh_2d from such a mesh, for ply-thickness sensitivities")


def _parameter_value(sections, p: LayupParameter, laminates=None) -> float:
    solid_use = False
    for an in sections:
        if an is None:
            continue
        if _is_solid(an):
            tags = an.mesh.plies or ()
            for e, t in enumerate(tags):
                if t is not None and tuple(t) == (p.laminate_id, p.ply):
                    if p.kind == "angle":
                        return float(an.mesh.theta[e])
                    solid_use = True
                    break
        elif p.laminate_id in an.laminates:
            ply = an.laminates[p.laminate_id].lcm_plies[p.ply]
            return float(ply.angle if p.kind == "angle" else ply.thickness)
    if solid_use:
        if laminates is None or p.laminate_id not in laminates:
            raise ValueError(f"{p.label}: the ply thickness of a 2D section needs its laminate (laminate.txt)")
        return float(laminates[p.laminate_id].plies[p.ply].thickness)
    raise ValueError(f"no section uses ply {p.ply + 1} of laminate {p.laminate_id}")


def _row(p: LayupParameter, value: float, r: Response, J: float, dJ: float) -> dict:
    rel = value / J * dJ if (p.kind == "thickness" and J != 0.0) else ""
    return {"parameter": p.label, "laminate_id": p.laminate_id, "ply": p.ply + 1, "kind": p.kind, "value": value,
            "response": r.label, "response_value": J, "derivative": dJ, "relative_derivative": rel}


def _strength_inputs(job_dir, elements, thin_walled, solid, element_objects, solver_type):
    """``(checks, gauss_xi)`` for ``strength`` responses (``layup_sensitivities(strength=)``)."""
    from onedfem.post_processing.failure import gauss_xi, section_strength_checks
    from onedfem.pre_processing import PLY_STRENGTH_FILE, parse_ply_strength_file

    if solver_type != "static":
        raise ValueError("strength responses need a linear static job")
    strengths = parse_ply_strength_file(os.path.join(job_dir, PLY_STRENGTH_FILE))
    if not strengths:
        raise ValueError(f"strength responses need {PLY_STRENGTH_FILE}: the plies have no strengths")
    if element_objects is None:
        raise ValueError("strength responses need the solved elements' Gauss points")
    ids = [int(el.element_id) for el in elements]
    checks = {eid: c for eid, (c, _) in section_strength_checks(job_dir, ids, thin_walled, solid, strengths).items()}
    return checks, [gauss_xi(obj) for obj in element_objects]


def write_layup_sensitivity(job_dir: str, job_results_dir: str, element_dictionary, elements, runner,
                            solver_type: str, element_objects=None) -> Optional[str]:
    """Write ``layup_sensitivity.csv`` for a job with ``layup_sensitivity.txt``; the path, or ``None``.
    ``element_objects`` (the solved elements' Gauss data) places the points of ``strength``
    responses, as ``ply_failure.csv``."""
    params, responses = parse_layup_sensitivity_file(os.path.join(job_dir, LAYUP_SENSITIVITY_FILE))
    if not params:
        return None
    from onedfem.pre_processing import mesh_dof_per_node, dof_names

    tw = element_dictionary.get("thin_walled_analysis_per_element")
    if tw is None:
        raise ValueError("layup sensitivities need thin-walled or 2D sections (laminate.txt, section_geometry.txt "
                         "or section_mesh_2d.txt)")
    loads = element_dictionary.get("wall_load_per_element")
    if loads is not None and any(f is not None and _kind(el) == "gbt" for el, f in zip(elements, loads)):
        raise NotImplementedError("layup sensitivities with wall loads on GBT elements: their generalised load "
                                  "moves with the cross-section modes and is not differentiated")
    solid = element_dictionary.get("solid_analysis_per_element")
    modes = element_dictionary.get("winkler_curvature")
    if solid is not None and modes is not None and any(
            s is not None and int(m) == 2 for s, m in zip(solid, np.asarray(modes))):
        raise NotImplementedError("layup sensitivities of 2D sections solved on the curved beam "
                                  "([winkler] 2) are not available: use [winkler] 1")
    tapers = element_dictionary.get("section_taper_per_element")
    strength = None
    if any(r.type == "strength" for r in responses):
        strength = _strength_inputs(job_dir, elements, tw, solid, element_objects, solver_type)
    if solid is not None:
        tw = tuple(s if s is not None else t for t, s in zip(tw, solid))
    dpn = mesh_dof_per_node(element_dictionary)
    names = dof_names(dpn)
    laminates = None
    lam_path = os.path.join(job_dir, "laminate.txt")
    if solid is not None and os.path.exists(lam_path):   # thickness values; tapers split by laminate
        from onedfem.pre_processing import parse_laminate_file

        laminates = parse_laminate_file(lam_path)

    def dof_index(node_id, dof):
        name = "W" if (dof == "Q1" and "W" in names) else dof
        if name not in names:
            raise ValueError(f"unknown DOF {dof!r}; the mesh has {names}")
        return int(node_id) * dpn + names.index(name)

    if solver_type == "static":
        rows = layup_sensitivities(elements, tw, params, K=runner.K_global, U=runner.U_global, F=runner.F_global,
                                   fixed_dofs=runner.fixed_dofs, responses=responses, dof_index=dof_index,
                                   laminates=laminates, tapers=tapers, strength=strength)
    elif solver_type == "eigen":
        rows = layup_sensitivities(elements, tw, params, K=runner.K_global, M=runner.M_global,
                                   frequencies_hz=runner.vibration_frequencies_hz,
                                   mode_shapes=runner.vibration_mode_shapes, responses=responses,
                                   laminates=laminates, tapers=tapers)
    elif solver_type == "buckling":
        rows = layup_sensitivities(elements, tw, params, K=runner.buckling_stiffness,
                                   fixed_dofs=runner.buckling_constrained_dofs,
                                   load_factors=runner.buckling_load_factors,
                                   mode_shapes=runner.buckling_mode_shapes,
                                   prestress=runner.buckling_prestress_u, responses=responses,
                                   laminates=laminates, tapers=tapers)
    else:
        raise ValueError(f"layup sensitivities need a static, eigen or linear buckling job, not {solver_type!r}")
    out_dir = os.path.join(job_results_dir, "secondary_results", "sensitivity")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "layup_sensitivity.csv")
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=LAYUP_SENSITIVITY_COLUMNS)
        w.writeheader()
        w.writerows(rows)
    return path
