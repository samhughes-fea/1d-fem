"""1d-fem beam models of the short cantilever cases, measured with the solid's functionals.

Every model is a 1d-fem job (``examples/_shared/thin_walled_jobs.py``) clamped at the root
with all extra DOFs held. Its span quantities are read from the nodal solution through the
element's own interpolation: the six beam DOFs and the warping amplitudes ``b`` are linear,
the distortional amplitudes ``a`` cubic Hermite in ``(a, a')`` (``LinearGBTBeamElement3D``).
At each sample the displacement of the midline points is the section's displacement map
times the interpolated generalised displacements, and ``cases.Functionals`` turns it into
twist, warping and distortion exactly as for the solid. Slopes use the derivative of the
same interpolation. Nothing is smoothed or joined between elements.

The displacement maps:

- **Timoshenko**: plane section plus the free Saint-Venant torsional warping
  ``omega theta_x'`` (its section warps freely, also at the clamp);
- **Benscoter**: plane section plus ``omega psi`` with its own warping DOF;
- **GBT, thin-walled section**: ``CrossSectionModes._displacement_map`` of the section the
  job builds (``hoop="restrained"``), at the point's wall and ``s``;
- **GBT, 2D section**: ``SolidCrossSectionModes`` nodal fields, averaged over the pair.
"""

from __future__ import annotations

import csv
import logging
import os
import shutil
from dataclasses import dataclass, replace
from typing import Dict, List, Optional, Tuple

import numpy as np

import cases as C

import thin_walled_jobs as common  # noqa: E402  (path set by cases)

GBT = "LinearGBTBeamElement3D"
TIMO = "LinearTimoshenkoBeamElement3D"
BENS = "LinearBenscoterBeamElement3D"


@dataclass(frozen=True)
class Model:
    """One beam model: element type, section kind (``thin`` or ``2d``) and mode counts."""

    key: str
    label: str
    element: str
    section: str = "thin"
    modes: int = 0
    shear_modes: int = 0
    n_sub: int = 4
    #: the tapered box's sections change shape along each element (``[Section_Taper_GBT]``)
    shape: bool = False


MODELS: List[Model] = [
    Model("timoshenko", "Timoshenko", TIMO),
    Model("benscoter", "Benscoter", BENS),
    Model("gbt_m0", "GBT thin, warping only", GBT),
    Model("gbt_m4", "GBT thin, 4 modes", GBT, modes=4),
    Model("gbt_m8", "GBT thin, 8 modes", GBT, modes=8),
    Model("gbt_m8_s8", "GBT thin, 8 modes + 8 shear-lag (8 per wall)", GBT, modes=8, shear_modes=8, n_sub=8),
    Model("gbt2d_m4", "GBT 2D, 4 modes", GBT, section="2d", modes=4),
    Model("gbt2d_m8", "GBT 2D, 8 modes", GBT, section="2d", modes=8),
]

#: run on the tapered box only
TAPERED_MODELS: List[Model] = [
    Model("gbt_m8_shape", "GBT thin, 8 modes, changing shape", GBT, modes=8, shape=True),
]


def n_elements(case: C.Case) -> int:
    """Beam elements: one per 12.5 mm, the solid's brick length."""
    return case.n_along


def _thin_section(model: Model, kind: str = "aluminium"):
    sec = C.box_section(kind)
    return replace(sec, n_sub=model.n_sub)


def _analysis(model: Model, kind: str = "aluminium", spec=None):
    from anisotropic_section_model.thin_walled import ThinWalledSectionAnalysis

    tw = common.build_analysis(_thin_section(model, kind) if spec is None else spec)
    return ThinWalledSectionAnalysis(tw.section, tw.laminates, hoop="restrained", n_sub=tw.n_sub)


_MODE_MEMO: Dict[tuple, tuple] = {}


def share_solid_modes() -> None:
    """Make every ``SolidCrossSectionModes`` of the same mesh and mode count return one
    solution of its eigenproblem.

    The box's flanges are alike, so its 2D distortional modes come in near-degenerate pairs
    whose basis depends on ARPACK's random start. The job and the displacement map here
    must use the same basis, so the first solution is kept (keyed on the rounded mesh
    coordinates, which the job reads back from ``section_mesh_2d.txt``)."""
    from functools import cached_property

    from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes as S

    prop = S.__dict__["_modes"]
    if getattr(prop.func, "_shared", False):
        return
    original = prop.func

    def modes(self):
        mesh = self.analysis.mesh
        key = (np.round(mesh.nodes, 9).tobytes(), repr(sorted(mesh.materials.items())), self.max_modes)
        if key not in _MODE_MEMO:
            _MODE_MEMO[key] = original(self)
        return _MODE_MEMO[key]

    modes._shared = True  # type: ignore[attr-defined]
    new = cached_property(modes)
    new.__set_name__(S, "_modes")
    S._modes = new


_THIN_MEMO: List[tuple] = []


def _thin_signature(analysis) -> Tuple[tuple, np.ndarray]:
    """What the modes of a thin-walled section depend on: its walls, and its numbers in one row,
    each in units of its own kind (lengths of the section, stiffnesses of its laminates)."""
    sec = analysis.section
    ids = tuple((w.wall_id, w.start, w.end, w.laminate_id) for w in sec.walls)
    pts = np.array([sec.points[k] for k in sorted(sec.points)], dtype=float).ravel()
    row = [pts / np.abs(pts).max()]
    for k in sorted(analysis.laminates):
        lam = analysis.laminates[k]
        A, B, D, H = (np.asarray(m()) for m in (lam.A, lam.B, lam.D, lam.H))
        row += [np.ravel(m) / np.abs(m).max() for m in (A, D, H)]
        row += [np.ravel(B) / (np.abs(A).max() * lam.thickness), np.log([np.abs(m).max() for m in (A, D, H)])]
    row.append(np.log([np.abs(pts).max()]))
    return (ids, analysis.hoop, str(analysis.n_sub), str(analysis.junctions)), np.concatenate(row)


def share_thin_modes() -> None:
    """Make every ``CrossSectionModes`` of the same thin-walled section return one solution of
    its eigenproblems, so the job and the displacement map here use the same basis.

    A mode's sign is arbitrary. The section model makes its largest entry positive, but on a
    symmetric section an antisymmetric mode has two largest entries, equal and opposite, and
    round-off picks one. The job reads its section back from text, so its round-off differs
    from the one of the section built here, and the two could disagree on the sign: read in
    the wrong sign, the torsion warping mode put the L/4 warping amplitude of the CFRP box 95
    times too high (EX-008). Sections equal to 1e-7, wider than the nine digits of the job's
    text, share the first solution."""
    from functools import cached_property

    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes as S

    def share(name: str) -> None:
        original = S.__dict__[name].func
        if hasattr(original, "_original"):            # already shared
            return

        def solve(self):
            ids, row = _thin_signature(self.analysis)
            key = (name, self.wall_theory, ids)
            for k, r, out in _THIN_MEMO:
                if k == key and r.shape == row.shape and np.abs(r - row).max() < 1e-7:
                    return out
            out = original(self)
            _THIN_MEMO.append((key, row, out))
            return out

        solve._original = original  # type: ignore[attr-defined]
        new = cached_property(solve)
        new.__set_name__(S, name)
        setattr(S, name, new)

    share("_modes")
    share("_warping_basis")


def _solid_modes(model: Model, kind: str = "aluminium"):
    from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    return SolidCrossSectionModes(SolidSectionAnalysis(C.box_mesh(kind)), max_modes=max(model.modes, 1))


def n_extra(model: Model, kind: str = "aluminium") -> int:
    if model.element == TIMO:
        return 0
    if model.element == BENS:
        return 1
    if model.section == "2d":
        sm = _solid_modes(model, kind)
        return sm.n_sv_warping + 2 * model.modes
    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

    return CrossSectionModes(_analysis(model, kind)).n_warping(model.shear_modes) + 2 * model.modes


def write_and_run(case: C.Case, model: Model, work: str) -> np.ndarray:
    """Run the job; return the nodal solution (n_nodes, stride)."""
    from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d
    from onedfem.workflow_orchestrator.run_job import process_job

    share_solid_modes()
    share_thin_modes()
    n_el = n_elements(case)
    kind = case.section
    spec = common.CantileverSpec(case.length, n_el, model.element, _thin_section(model, kind),
                                 tip_load=_tip_load(case.tip), modes=model.modes,
                                 shear_modes=model.shear_modes, warping=1 if model.element == BENS else 0)
    name = f"{case.name}_{model.key}"
    jd = os.path.join(work, "jobs", name)
    common.write_job(jd, spec)
    ne = n_extra(model, kind)
    dofs = common.STANDARD_DOFS + [f"Q{k}" for k in range(1, ne + 1)]
    rows = [(0, d) for d in dofs]
    if case.tip_kind == "rigid":
        # a rigid tip plate: the tip section neither warps nor distorts
        rows += [(n_el, f"Q{k}") for k in range(1, ne + 1)]
    if case.rib is not None and model.modes:
        node = int(round(case.rib * n_el))
        p = ne - 2 * model.modes
        rows += [(node, f"Q{p + 2 * k + 1}") for k in range(model.modes)]
    with open(os.path.join(jd, "prescribed_displacement.txt"), "w", encoding="utf-8") as f:
        f.write("[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n")
        f.writelines(f"{i} {n} {d} 0.0 displacement\n" for i, (n, d) in enumerate(rows))
    if case.web_load:
        with open(os.path.join(jd, "wall_load.txt"), "w", encoding="utf-8") as f:
            f.write("[Wall_Load]\n[element_id] [wall_id] [p_x] [p_s] [p_n]\n")
            f.writelines(f"{e} {C.RIGHT_WEB} 0.0 {case.web_load:.9g} 0.0\n" for e in range(n_el))
    if model.section == "2d":
        os.remove(os.path.join(jd, "section_geometry.txt"))
        os.remove(os.path.join(jd, "laminate.txt"))
        write_section_mesh_2d(os.path.join(jd, "section_mesh_2d.txt"), {1: C.box_mesh(kind)})
    if case.stations:
        with open(os.path.join(jd, "stress_stations.txt"), "w", encoding="utf-8") as f:
            f.write("[Stress_Station]\n[x]\n")
            for s in case.stations:
                e = min(int(s * n_el), n_el - 1)
                f.write(f"{(e + 0.5) * case.length / n_el:.9g}\n")
            f.write("[Wall_Points]\ngauss\n")
    res = common.results_dir(os.path.join(work, "results", name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    out = U.reshape(n_el + 1, -1)
    ws = os.path.join(res, "secondary_results", "wall_stresses", "wall_stresses.csv")
    flange = []
    if case.stations and os.path.isfile(ws):
        with open(ws, newline="", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                if int(r["wall_id"]) == C.TOP_FLANGE and r["mode"] == "":
                    flange.append(r)
    shutil.rmtree(res, ignore_errors=True)
    return out, flange


def _tip_load(forces) -> List[float]:
    """1d-fem point load ``[F_x, F_y, F_z, M_x, M_y, M_z]`` from ASM ``[N, M_y, M_z, V_y, V_z, T]``."""
    N, My, Mz, Vy, Vz, T = forces
    return [N, Vy, Vz, T, My, Mz]


class SectionMap:
    """Displacement of the midline points per generalised displacement of a model."""

    def __init__(self, model: Model, pts: C.MidlinePoints, omega: np.ndarray, kind: str = "aluminium", spec=None):
        n = len(pts.yz)
        y, z = pts.yz[:, 0], pts.yz[:, 1]
        self.p = self.m = 0
        if model.element in (TIMO, BENS):
            Pi = np.zeros((n, 3, 7))
            Pi[:, 0, 0], Pi[:, 0, 4], Pi[:, 0, 5] = 1.0, z, -y
            Pi[:, 1, 1], Pi[:, 1, 3] = 1.0, -z
            Pi[:, 2, 2], Pi[:, 2, 3] = 1.0, y
            Pi[:, 0, 6] = omega
            self.Pi = Pi
            self.kind = "timoshenko" if model.element == TIMO else "benscoter"
            return
        self.kind = "gbt"
        if model.section == "thin":
            from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

            tw = _analysis(model, kind, spec)
            cs = CrossSectionModes(tw)
            X, Om = cs._check(model.modes), cs._check_warping(model.shear_modes)
            rows = []
            for wid, s in zip(pts.wall, pts.s):
                g = tw.point_at(int(wid), float(s))
                rows.append(cs._displacement_map(g, X, Om)[0])
            self.Pi = np.array(rows)
            self.p, self.m = Om.shape[1], X.shape[1]
        else:
            sm = _solid_modes(model, kind)
            Om, D, U, _ = sm._fields(model.modes)
            P, m = Om.shape[1], model.modes
            rows = []
            for a, b in pts.pairs:
                Pi = np.zeros((3, 6 + P + 2 * m))
                for i in (a, b):
                    Pi[0, 6:6 + P] += 0.5 * Om[3 * i]
                    Pi[1, 6 + P:6 + P + m] += 0.5 * D[3 * i + 1]
                    Pi[2, 6 + P:6 + P + m] += 0.5 * D[3 * i + 2]
                    Pi[0, 6 + P + m:] += 0.5 * U[3 * i]
                rows.append(Pi)
            Pi = np.array(rows)
            Pi[:, 0, 0], Pi[:, 0, 4], Pi[:, 0, 5] = 1.0, z, -y
            Pi[:, 1, 1], Pi[:, 1, 3] = 1.0, -z
            Pi[:, 2, 2], Pi[:, 2, 3] = 1.0, y
            self.Pi = Pi
            self.p, self.m = P, m


def generalised(smap: SectionMap, U: np.ndarray, x_nodes: np.ndarray, n_per: int = 9):
    """Samples ``(x, q, q')`` inside every element from the element interpolation, ``NaN`` rows
    between elements. ``q`` is in the order of ``SectionMap.Pi``."""
    from onedfem.pre_processing.element_library.linear.beam.fosdt.gbt.utilities.shape_functions import hermite_x

    xs, qs, dqs = [], [], []
    nq = smap.Pi.shape[2]
    for e in range(len(x_nodes) - 1):
        L = float(x_nodes[e + 1] - x_nodes[e])
        U1, U2 = U[e], U[e + 1]
        for xi in np.linspace(-1.0, 1.0, n_per):
            L1, L2 = 0.5 * (1 - xi), 0.5 * (1 + xi)
            q, dq = np.zeros(nq), np.zeros(nq)
            q[:6] = L1 * U1[:6] + L2 * U2[:6]
            dq[:6] = (U2[:6] - U1[:6]) / L
            if smap.kind == "timoshenko":
                q[6], dq[6] = dq[3], 0.0              # free warping: psi = theta_x' (linear theta_x)
            elif smap.kind == "benscoter":
                q[6], dq[6] = L1 * U1[6] + L2 * U2[6], (U2[6] - U1[6]) / L
            else:
                p, m = smap.p, smap.m
                q[6:6 + p] = L1 * U1[6:6 + p] + L2 * U2[6:6 + p]
                dq[6:6 + p] = (U2[6:6 + p] - U1[6:6 + p]) / L
                H, dH, d2H = hermite_x(float(xi), L)
                for k in range(m):
                    c = 6 + p + 2 * k
                    ak = np.array([U1[c], U1[c + 1], U2[c], U2[c + 1]])
                    q[6 + p + k], q[6 + p + m + k] = H @ ak, dH @ ak
                    dq[6 + p + k], dq[6 + p + m + k] = dH @ ak, d2H @ ak
            xs.append(x_nodes[e] + 0.5 * (1 + xi) * L)
            qs.append(q)
            dqs.append(dq)
        xs.append(np.nan)
        qs.append(np.full(nq, np.nan))
        dqs.append(np.full(nq, np.nan))
    return np.array(xs), np.array(qs), np.array(dqs)


def span_quantities(fun: C.Functionals, smap: SectionMap, U: np.ndarray, x_nodes: np.ndarray) -> Dict[str, list]:
    """Twist, twist rate, warping and distortion along the beam (``NaN`` between elements)."""
    xs, qs, dqs = generalised(smap, U, x_nodes)
    out: Dict[str, list] = {"x": [], "theta": [], "dtheta": [], "psi": [], "chi": [], "w": []}
    for x, q, dq in zip(xs, qs, dqs):
        out["x"].append(float(x))
        if np.isnan(x):
            for k in ("theta", "dtheta", "psi", "chi", "w"):
                out[k].append(float("nan"))
            continue
        a = fun.evaluate(smap.Pi @ q)
        d = fun.evaluate(smap.Pi @ dq)
        out["theta"].append(a["theta"])
        out["dtheta"].append(d["theta"])
        out["psi"].append(a["psi"])
        out["chi"].append(a["chi"])
        out["w"].append(a["w"])
    return out


def nodal_quantities(fun: C.Functionals, smap: SectionMap, U: np.ndarray, x_nodes: np.ndarray) -> Dict[str, list]:
    """The same quantities at the nodes (the values the plots mark)."""
    xs, qs, _ = generalised(smap, U, x_nodes, n_per=2)
    keep = [i for i, x in enumerate(xs) if not np.isnan(x)]
    out: Dict[str, list] = {"x": [], "theta": [], "psi": [], "chi": []}
    seen = set()
    for i in keep:
        x = round(float(xs[i]), 12)
        if x in seen:
            continue
        seen.add(x)
        a = fun.evaluate(smap.Pi @ qs[i])
        out["x"].append(float(xs[i]))
        for k in ("theta", "psi", "chi"):
            out[k].append(a[k])
    return out


def flange_rows(rows: List[dict]) -> Dict[str, list]:
    """Mid-surface ``sigma_xx`` of the top flange per station: the mean of the ply's two faces."""
    acc: Dict[tuple, list] = {}
    for r in rows:
        key = (round(float(r["x"]), 9), round(float(r["y"]), 9))
        acc.setdefault(key, []).append(float(r["sigma_xx"]))
    out: Dict[str, list] = {"x": [], "y": [], "sigma_xx": []}
    for (x, y), v in sorted(acc.items()):
        out["x"].append(x)
        out["y"].append(y)
        out["sigma_xx"].append(float(np.mean(v)))
    return out


def run_model(case: C.Case, model: Model, work: str, fun: C.Functionals, pts: C.MidlinePoints,
              omega: np.ndarray) -> Optional[Dict]:
    if case.web_load and model.section == "2d":
        return None                                   # wall loads need a thin-walled section
    U, flange = write_and_run(case, model, work)
    x_nodes = np.linspace(0.0, case.length, U.shape[0])
    smap = SectionMap(model, pts, omega, case.section)
    return {"model": model.key, "label": model.label, "span": span_quantities(fun, smap, U, x_nodes),
            "nodes": nodal_quantities(fun, smap, U, x_nodes), "flange": flange_rows(flange)}


def run_eigen(model: Model, length: float, n_el: int, work: str, n_modes: int = 24, omega: float = 0.0,
              hub: float = 0.0, prestress: bool = True) -> List[float]:
    """Natural frequencies (Hz) of the clamped box cantilever (free tip) with ``model``.

    With ``omega`` (rad/s) the box spins about ``z`` through ``(-hub, 0, 0)`` and the
    frequencies are those of the rotating frame (``[Rotation]``: centrifugal prestress
    ``K_sigma``, spin softening and the propeller term, no Coriolis terms)."""
    from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d
    from onedfem.workflow_orchestrator.run_job import process_job

    share_solid_modes()
    share_thin_modes()
    spec = common.CantileverSpec(length, n_el, model.element, _thin_section(model), tip_load=[0.0] * 6,
                                 modes=model.modes, shear_modes=model.shear_modes,
                                 warping=1 if model.element == BENS else 0)
    name = f"eigen_{model.key}" + (f"_w{omega:g}" if omega else "")
    jd = os.path.join(work, "jobs", name)
    common.write_job(jd, spec)
    dofs = common.STANDARD_DOFS + [f"Q{k}" for k in range(1, n_extra(model) + 1)]
    with open(os.path.join(jd, "prescribed_displacement.txt"), "w", encoding="utf-8") as f:
        f.write("[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n")
        f.writelines(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(dofs))
    with open(os.path.join(jd, "simulation_settings.txt"), "w", encoding="utf-8") as f:
        f.write(f"[Simulation]\n[Type]\neigen\n\n[Eigen]\nnum_modes = {n_modes}\n")
        if omega:
            f.write(f"\n[Rotation]\nomega = {omega!r}\naxis = 0, 0, 1\norigin = {-hub!r}, 0, 0\n"
                    f"gyroscopic = false\nprestress = {'true' if prestress else 'false'}\n")
    rho = C.box_mesh().materials[1].rho
    with open(os.path.join(jd, "material.txt"), "w", encoding="utf-8") as f:
        f.write("[Material]\n[element_id] [E] [G] [nu] [rho]\n"
                + "".join(f"{e} 7e10 2.69e10 0.3 {rho:.9g}\n" for e in range(n_el)))
    if model.section == "2d":
        os.remove(os.path.join(jd, "section_geometry.txt"))
        os.remove(os.path.join(jd, "laminate.txt"))
        write_section_mesh_2d(os.path.join(jd, "section_mesh_2d.txt"), {1: C.box_mesh()})
    res = common.results_dir(os.path.join(work, "results", name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    path = os.path.join(res, "primary_results", "modal_results", f"{name}_frequencies.txt")
    out = [float(v) for v in np.atleast_1d(np.loadtxt(path))]
    shutil.rmtree(res, ignore_errors=True)
    return out
