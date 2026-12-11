"""The general mode-basis beam (R23) on the short cantilevers, when the section provider has it.

Needs a section provider with ``SectionAnalysis.mode_basis`` (contract 3.5) and 1d-fem's
``LinearGeneralisedModeBeamElement3D``; without them it says so and stops. It runs the
tip-load cases (the element takes no wall loads yet) with ASM's ``"beam"`` and
``"solid_gbt"`` bases, clamped at the root (every amplitude held), and measures them with
the solid's functionals like every other model. Once the spectral basis (P2) lands, add
its kind to ``BASES``.

``ModeBasis`` does not hand out its fields ``Phi``, which the displacement of the midline
points needs, so this script keeps the ``Phi`` that ``solid_mode_basis`` builds. The first
six fields are the plane-section motions; for them the 1d-fem nodal DOFs are used directly,
since the provider maps only those six between frames.

    python validation/short_cantilever_modes/mode_basis_preview.py
"""

from __future__ import annotations

import importlib
import importlib.util
import inspect
import json
import os
import sys
import tempfile
from typing import Dict, List

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import beams as B  # noqa: E402
import cases as C  # noqa: E402

# load this folder's run.py by path: other folders also have a run.py
_spec = importlib.util.spec_from_file_location("short_cantilever_run", os.path.join(HERE, "run.py"))
R = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(R)

MB = "LinearGeneralisedModeBeamElement3D"
BASES = [("beam", 0, "mode basis: beam"), ("solid_gbt", 4, "mode basis: solid GBT, 4 modes"),
         ("solid_gbt", 8, "mode basis: solid GBT, 8 modes")]
_PHI: List[np.ndarray] = []


def available() -> bool:
    try:
        from anisotropic_section_model.section_analysis import SectionAnalysis
        from onedfem.pre_processing.element_library.element_factory import ElementFactory
    except ImportError:
        return False
    return "mode_basis" in getattr(SectionAnalysis, "__dataclass_fields__", {}) and \
        ElementFactory.element_class(MB) is not None


def _keep_phi() -> None:
    """Re-define ``solid_mode_basis`` so that it also keeps its ``Phi``."""
    from anisotropic_section_model.solid import mode_basis as mb

    if getattr(mb.solid_mode_basis, "_keeps_phi", False):
        return
    src = inspect.getsource(mb.solid_mode_basis)
    src = src.replace("    Phi = np.hstack([P, E])\n", "    Phi = np.hstack([P, E])\n    _PHI_SINK.append(Phi)\n")
    ns = dict(vars(mb))
    ns["_PHI_SINK"] = _PHI
    exec(compile(src, mb.__file__, "exec"), ns)  # noqa: S102 - same source, one added line
    fn = ns["solid_mode_basis"]
    fn._keeps_phi = True
    mb.solid_mode_basis = fn
    for name, mod in list(sys.modules.items()):
        if name.startswith("anisotropic_section_model") and getattr(mod, "solid_mode_basis", None) is not None:
            mod.solid_mode_basis = fn


def _elements(sa, L: float, n_el: int, jr: str):
    from onedfem.pre_processing.element_library.dof_layout import mesh_dof_per_node
    from onedfem.pre_processing.element_library.element_factory import ElementFactory

    Cls = getattr(importlib.import_module(ElementFactory.ELEMENT_CLASS_MAP[MB]), MB)
    o = {"axial": 2, "bending_y": 2, "bending_z": 2, "shear_y": 2, "shear_z": 2, "torsion": 2, "load": 2}
    ed = {"ids": np.arange(n_el), "connectivity": np.column_stack([np.arange(n_el), np.arange(1, n_el + 1)]),
          "types": np.array([MB] * n_el), "warping": np.zeros(n_el, dtype=np.int8),
          "integration_orders": {k: np.full(n_el, v) for k, v in o.items()},
          "section_analysis_per_element": tuple([sa] * n_el), "extra_dofs": np.full(n_el, sa.mode_basis.n - 6)}
    x = np.linspace(0.0, L, n_el + 1)
    coords = np.column_stack([x, 0 * x, 0 * x])
    mat = {k: np.full(n_el, v) for k, v in dict(E=70e9, G=27e9, nu=0.3, rho=0.0).items()}
    sec = {k: np.full(n_el, v) for k, v in dict(A=1e-3, I_x=0.0, I_y=1e-8, I_z=1e-8, J_t=1e-9, kappa=5 / 6,
                                                alpha=0.0, y_sc=0.0, z_sc=0.0, Gamma=1e-9).items()}
    for sub in ("element_stiffness_matrices", "element_force_vectors", "logs"):
        os.makedirs(os.path.join(jr, sub), exist_ok=True)
    out = []
    for e in range(n_el):
        el = Cls(element_id=e, element_dictionary=ed, grid_dictionary={"coordinates": coords},
                 material_dictionary=mat, section_dictionary=sec, point_load_array=np.empty((0, 9)),
                 distributed_load_array=np.empty((0, 9)), job_results_dir=jr)
        el.logger_operator = None
        out.append(el)
    return out, mesh_dof_per_node(ed)


def clamped_tip(sa, L: float, n_el: int, tip: List[float], tip_extra=None) -> np.ndarray:
    """Nodal solution (n_nodes, dpn) of a cantilever with every root amplitude held.

    ``tip`` loads the six standard DOFs; ``tip_extra`` (dpn - 6), when given, loads the
    other amplitudes (the work of the tip traction on their fields)."""
    els, dpn = _elements(sa, L, n_el, tempfile.mkdtemp(prefix="mb_"))
    n = dpn * (n_el + 1)
    K = np.zeros((n, n))
    for el in els:
        g = el.assemble_global_dof_indices()
        K[np.ix_(g, g)] += el.element_stiffness_matrix().K_e
    F = np.zeros(n)
    F[dpn * n_el:dpn * n_el + 6] = tip
    if tip_extra is not None:
        F[dpn * n_el + 6:dpn * (n_el + 1)] = tip_extra
    free = np.arange(dpn, n)
    U = np.zeros(n)
    U[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])
    return U.reshape(n_el + 1, dpn)


def span(fun: C.Functionals, Phi_pts: np.ndarray, U: np.ndarray, x_nodes: np.ndarray, n_per: int = 9) -> Dict:
    """Quantities along the beam from the linear amplitudes (``NaN`` between elements)."""
    out: Dict[str, list] = {"x": [], "theta": [], "dtheta": [], "psi": [], "chi": [], "w": []}
    for e in range(len(x_nodes) - 1):
        L = x_nodes[e + 1] - x_nodes[e]
        for xi in np.linspace(-1, 1, n_per):
            q = 0.5 * (1 - xi) * U[e] + 0.5 * (1 + xi) * U[e + 1]
            dq = (U[e + 1] - U[e]) / L
            a, d = fun.evaluate(Phi_pts @ q), fun.evaluate(Phi_pts @ dq)
            out["x"].append(float(x_nodes[e] + 0.5 * (1 + xi) * L))
            for k in ("theta", "psi", "chi", "w"):
                out[k].append(a[k])
            out["dtheta"].append(d["theta"])
        for k in out:
            out[k].append(float("nan"))
    return out


def main() -> Dict:
    if not available():
        print("the section provider has no mode_basis or 1d-fem has no mode-basis element: nothing to run")
        return {}
    _keep_phi()
    B.share_solid_modes()
    from anisotropic_section_model.section_analysis import SectionAnalysis
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    mesh = C.box_mesh()
    pts = C.midline_points(mesh, C.box_section())
    om = C.torsional_warping(mesh, pts)
    fun = C.Functionals(pts, om)
    solid = SolidSectionAnalysis(mesh)
    out: Dict = {}
    for kind, n_modes, label in BASES:
        _PHI.clear()
        kw = {"mode_basis": kind} if kind == "beam" else {"mode_basis": kind, "mode_basis_modes": n_modes}
        sa = SectionAnalysis.from_solid(solid, **kw)
        Phi = _PHI[-1]
        Pi = np.zeros((len(pts.yz), 3, Phi.shape[1]))
        y, z = pts.yz[:, 0], pts.yz[:, 1]
        Pi[:, 0, 0], Pi[:, 0, 4], Pi[:, 0, 5] = 1.0, z, -y
        Pi[:, 1, 1], Pi[:, 1, 3] = 1.0, -z
        Pi[:, 2, 2], Pi[:, 2, 3] = 1.0, y
        for c in range(3):
            Pi[:, c, 6:] = 0.5 * (Phi[3 * pts.pairs[:, 0] + c, 6:] + Phi[3 * pts.pairs[:, 1] + c, 6:])
        key = f"mb_{kind}_{n_modes}"
        import make_reference as MR

        for name in ("torque", "flap_shear"):
            case = C.CASES[name]
            # the Saint-Venant tip traction of the solid, as work on every field
            f = MR.tip_traction_forces(mesh, case.tip).ravel()
            extra = Phi[:, 6:].T @ f
            U = clamped_tip(sa, case.length, case.n_along, B._tip_load(case.tip), extra)
            x_nodes = np.linspace(0, case.length, U.shape[0])
            sp = span(fun, Pi, U, x_nodes)
            nodes = {k: [fun.evaluate(Pi @ U[i])[k] for i in range(U.shape[0])] for k in ("theta", "psi", "chi")}
            res = {"model": key, "label": label, "span": sp, "nodes": nodes, "flange": {"x": [], "y": [], "sigma_xx": []}}
            out.setdefault(name, []).append(res)
    summary = {name: R.compare(name, R.load_reference(name), res) for name, res in out.items()}
    with open(os.path.join(HERE, "summary_mode_basis.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=1)
    for name, s in summary.items():
        print(f"\n{name}")
        for q, row in s.items():
            cells = "  ".join(f"{k}: {100 * v['error']:+.2f}%" for k, v in row.items() if k != "solid")
            print(f"  {q:40s} solid {row['solid']:.4e}  {cells}")
    return out


if __name__ == "__main__":
    main()
