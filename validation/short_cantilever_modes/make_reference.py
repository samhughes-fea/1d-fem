"""CalculiX ``C3D20`` references for the short cantilever cases (``cases.py``).

The box's 2D section mesh is extruded into 20-node bricks (``iea15mw_sections/prism.py``),
clamped at the root (all translations of the root face). The loads:

- **Tip loads** are the Saint-Venant traction of the tip forces, from ASM's 2D analysis of
  the same mesh (``SolidSectionAnalysis.point_stresses``), lumped consistently onto the tip
  face nodes with the section's own quadrature. The tip is otherwise free, so it warps and
  distorts as the beam's free end does and adds no end effect of its own.
- **The web load** is a uniform vertical body force over the right web's bricks, scaled so
  its resultant is exactly ``p h L`` (``h`` the midline web depth).
- **A rib** is a rigid in-plane diaphragm: at the rib's node layer every node's in-plane
  displacement follows ``(v0 - theta z, w0 + theta y)`` of three helper DOFs, and the axial
  displacement stays free.

From the solution it keeps, at every node layer of the prism, the span quantities of
``cases.Functionals`` (twist, warping, distortion and the rigid motion), and the Gauss-point
axial stress of the top flange's bricks at the case's stations. Writes
``reference_<case>.json`` here. Needs ``ccx`` on the PATH (a few minutes for all cases)::

    python validation/short_cantilever_modes/make_reference.py [case ...]
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
from typing import Dict, List

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
for _p in (HERE, REPO, os.path.join(REPO, "validation", "iea15mw_sections")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import cases as C  # noqa: E402
import taper as TP  # noqa: E402

GAUSS = 1.0 / np.sqrt(3.0)
ELEMENT = "C3D20"
_G3 = (-np.sqrt(0.6), 0.0, np.sqrt(0.6))
_W3 = (5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0)
# C3D20 integration points in CalculiX order: xi fastest, then eta, then zeta (along x)
GP_NATURAL = [(i, j, k) for k in _G3 for j in _G3 for i in _G3]


def _fmt(v: float) -> str:
    return f"{v:.10e}"


def tip_traction_forces(mesh, forces) -> np.ndarray:
    """Consistent nodal forces (n_nodes_2d, 3) ``[f_x, f_y, f_z]`` of the Saint-Venant traction
    ``sigma . e_x`` of ``forces`` (``FORCES`` order) on the tip face."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    sa = SolidSectionAnalysis(mesh)
    states = sa.point_stresses(forces)
    f = np.zeros((mesh.nodes.shape[0], 3))
    for p, st in zip(sa._points, states):
        sig = st.stress                                   # [xx, yy, zz, yz, xz, xy]
        t = np.array([sig[0], sig[5], sig[4]])            # traction on the +x face
        nodes = np.asarray(p.dofs[0::3]) // 3
        f[nodes] += p.weight * np.outer(p.N, t)
    return f


def resultants(yz: np.ndarray, f: np.ndarray) -> np.ndarray:
    """``[F_x, F_y, F_z, M_x, M_y, M_z]`` of nodal forces ``f`` at section points ``yz`` (x = 0)."""
    y, z = yz[:, 0], yz[:, 1]
    return np.array([f[:, 0].sum(), f[:, 1].sum(), f[:, 2].sum(), (y * f[:, 2] - z * f[:, 1]).sum(),
                     (z * f[:, 0]).sum(), (-y * f[:, 0]).sum()])


def web_elements(mesh) -> List[int]:
    """2D elements of the right web (centroid within a wall thickness of its midline, below
    the flanges' inner faces)."""
    out = []
    for e, conn in enumerate(mesh.elements):
        y, z = mesh.nodes[conn[:4]].mean(axis=0)
        if abs(y - C.WIDTH / 2) < C.THICK and abs(z) < C.DEPTH / 2 - C.THICK / 2:
            out.append(e)
    return out


def write_deck(case: C.Case, mesh, path: str) -> Dict:
    """Write the case's deck; return the bookkeeping to read it."""
    import prism

    n_al, L = case.n_along, case.length
    book = prism.write_deck(mesh, L, n_al, path, (0, n_al), steps=[], element=ELEMENT)
    with open(path, encoding="utf-8") as f:
        text = f.read()
    if case.taper != 1.0:
        text = _taper_nodes(text, case)
    rigid = case.tip_kind == "rigid"
    if not rigid:
        # free tip: drop the rigid tip body; the two reference nodes are held
        text = re.sub(r"\*RIGID BODY[^\n]*\n", "", text)
    nid = book["nid"]
    n2 = mesh.nodes.shape[0]
    extra: List[str] = []
    next_id = book["rot"] + 1
    if case.rib is not None:
        k = 2 * int(round(case.rib * n_al))
        helpers = [next_id, next_id + 1, next_id + 2]          # v0, w0, theta in their dof 1
        next_id += 3
        extra.append("*NODE")
        extra += [f"{h}, {_fmt(case.rib * L)}, 0.0, 0.0" for h in helpers]
        extra.append("*BOUNDARY")
        extra += [f"{h}, 2, 3, 0.0" for h in helpers]
        for i in range(n2):
            node = nid[(k, i)]
            y, z = mesh.nodes[i]
            extra += ["*EQUATION", "3", f"{node}, 2, 1.0, {helpers[0]}, 1, -1.0, {helpers[2]}, 1, {_fmt(z)}"]
            extra += ["*EQUATION", "3", f"{node}, 3, 1.0, {helpers[1]}, 1, -1.0, {helpers[2]}, 1, {_fmt(-y)}"]
    head, steps = text.split("*BOUNDARY\nROOT", 1)
    steps = "*BOUNDARY\nROOT" + steps
    lines = [head.rstrip("\n")] + extra + [steps.rstrip("\n")]
    if not rigid:
        lines += ["*BOUNDARY", f"{book['ref']}, 1, 3, 0.0", f"{book['rot']}, 1, 3, 0.0"]
    lines += ["*STEP", "*STATIC"]
    applied = np.zeros(6)
    if rigid:
        N, My, Mz, Vy, Vz, T = case.tip
        applied += np.array([N, Vy, Vz, T, My, Mz])
        lines.append("*CLOAD")
        lines += [f"{book['ref']}, {d + 1}, {_fmt(v)}" for d, v in enumerate((N, Vy, Vz)) if v]
        lines += [f"{book['rot']}, {d + 1}, {_fmt(v)}" for d, v in enumerate((T, My, Mz)) if v]
    elif any(case.tip):
        tip_mesh = mesh if case.taper == 1.0 else TP.mesh_at(case.section, float(TP.depth(case, L)))
        f = tip_traction_forces(tip_mesh, case.tip)
        applied += resultants(tip_mesh.nodes, f)
        lines.append("*CLOAD")
        top = 2 * n_al
        for i in range(n2):
            for d in range(3):
                if f[i, d] != 0.0:
                    lines.append(f"{nid[(top, i)]}, {d + 1}, {_fmt(f[i, d])}")
    if case.web_load:
        web = web_elements(mesh)
        area = sum(_area(mesh, e) for e in web)
        body = case.web_load * C.DEPTH / area
        ids = [e * n_al + j + 1 for e in web for j in range(n_al)]
        lines.append("*ELSET, ELSET=WEB")
        for a in range(0, len(ids), 12):
            lines.append(", ".join(map(str, ids[a:a + 12])) + ",")
        lines += ["*DLOAD", f"WEB, BZ, {_fmt(body)}"]
        y_web = float(np.mean([mesh.nodes[mesh.elements[e][:4]].mean(axis=0)[0] for e in web]))
        applied += np.array([0, 0, case.web_load * C.DEPTH * L, case.web_load * C.DEPTH * L * y_web, 0, 0])
    # top-flange bricks at the stations
    flange = [e for e, conn in enumerate(mesh.elements) if mesh.nodes[conn[:4]].mean(axis=0)[1] > C.DEPTH / 2 - C.THICK]
    rows = sorted({min(int(s * n_al), n_al - 1) for s in case.stations})
    st_ids = [e * n_al + j + 1 for e in flange for j in rows]
    lines.append("*NODE PRINT, NSET=NALL\nU")
    if st_ids:
        lines.append("*ELSET, ELSET=FLANGE")
        for a in range(0, len(st_ids), 12):
            lines.append(", ".join(map(str, st_ids[a:a + 12])) + ",")
        lines += ["*EL PRINT, ELSET=FLANGE, GLOBAL=YES", "S"]
    lines.append("*END STEP")
    body_text = "\n".join(lines) + "\n"
    body_text = body_text.replace("*HEADING\n", "*HEADING\n", 1)
    # every node in NALL
    n_nodes = len(nid)
    body_text = body_text.replace("*ELEMENT,", f"*NSET, NSET=NALL, GENERATE\n1, {n_nodes}, 1\n*ELEMENT,", 1)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(body_text)
    return {"nid": nid, "n2": n2, "flange": flange, "rows": rows, "applied": applied.tolist()}


def _taper_nodes(text: str, case: C.Case) -> str:
    """Move every node of the prism deck to the tapered box's height at its ``x``."""
    head, rest = text.split("*NODE\n", 1)
    body, tail = rest.split("\n*", 1)
    lines = []
    for ln in body.splitlines():
        nid, x, y, z = (v.strip() for v in ln.split(","))
        zz = float(TP.map_z(float(z), float(TP.depth(case, float(x)))))
        lines.append(f"{nid}, {x}, {y}, {_fmt(zz)}")
    return head + "*NODE\n" + "\n".join(lines) + "\n*" + tail


def _area(mesh, e: int) -> float:
    from anisotropic_section_model.solid.elements import shape

    conn = mesh.elements[e]
    X = mesh.nodes[conn]
    a = 0.0
    for xi in (-GAUSS, GAUSS):
        for eta in (-GAUSS, GAUSS):
            _, dN = shape(mesh.kinds[e], xi, eta)
            a += float(np.linalg.det(dN @ X))
    return a


def read_dat(path: str):
    """Nodal displacements ``{node: (3,)}`` and element stresses ``{(elem, ip): (6,)}``."""
    U: Dict[int, np.ndarray] = {}
    S: Dict[tuple, np.ndarray] = {}
    mode = None
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s.startswith("displacements"):
                mode = "u"
                continue
            if s.startswith("stresses"):
                mode = "s"
                continue
            if not s:
                continue
            parts = s.split()
            try:
                if mode == "u" and len(parts) == 4:
                    U[int(parts[0])] = np.array([float(v) for v in parts[1:]])
                elif mode == "s" and len(parts) in (8, 9):
                    # printed in global axes (GLOBAL=YES); a ninth token marks an oriented element
                    S[(int(parts[0]), int(parts[1]))] = np.array([float(v) for v in parts[2:8]])
            except ValueError:
                mode = None
    return U, S


def extract(case: C.Case, mesh, book: Dict, U: Dict, S: Dict) -> Dict:
    """Span quantities at every node layer and the flange Gauss stresses."""
    from anisotropic_section_model.solid.elements import shape

    pts = C.midline_points(mesh, C.box_section(case.section))
    fun = C.Functionals(pts, C.torsional_warping(mesh, pts))
    nid = book["nid"]
    n_al, L = case.n_along, case.length
    layers = []
    for k in range(2 * n_al + 1):
        x = L * k / (2 * n_al)
        if case.taper != 1.0:                     # the measure of the box at this layer's depth
            fun, pts, _ = TP.measures_at(case.section, float(TP.depth(case, x)))
        disp = np.array([0.5 * (U[nid[(k, a)]] + U[nid[(k, b)]]) for a, b in pts.pairs])
        layers.append({"x": x, **fun.evaluate(disp)})
    gauss = []
    for e in book["flange"]:
        conn = mesh.elements[e]
        X = mesh.nodes[conn]
        for j in book["rows"]:
            eid = e * n_al + j + 1
            x0, h = L * j / n_al, L / n_al
            for ip, (xi, eta, zeta) in enumerate(GP_NATURAL, start=1):
                N, dN = shape(mesh.kinds[e], xi, eta)
                y, z = N @ X
                w = _W3[_G3.index(xi)] * _W3[_G3.index(eta)] * abs(float(np.linalg.det(dN @ X)))
                sxx, syy, szz, sxy, sxz, syz = S[(eid, ip)]
                glob = np.array([[sxx, sxy, sxz], [sxy, syy, syz], [sxz, syz, szz]])   # GLOBAL=YES
                gauss.append({"row": j, "x": x0 + 0.5 * (1 + zeta) * h, "y": float(y), "z": float(z),
                              "sigma_xx": float(glob[0, 0]), "tau_xy": float(glob[0, 1]), "w": w})
    return {"case": case.name, "length": L, "n_along": n_al, "element": ELEMENT,
            "applied_resultants": book["applied"], "layers": layers, "flange_gauss": gauss,
            "points": {"yz": pts.yz.tolist(), "wall": pts.wall.tolist(), "s": pts.s.tolist()}}


def run_case(case: C.Case, work_dir: str = "") -> Dict:
    mesh = C.box_mesh(case.section)
    work_dir = work_dir or tempfile.mkdtemp(prefix=f"scl_{case.name}_")
    deck = os.path.join(work_dir, "box.inp")
    book = write_deck(case, mesh, deck)
    # one thread: multithreaded SPOOLES (ccx 2.21) gave different answers run to run on these decks
    import prism

    env = prism.ccx_env()
    with open(os.path.join(work_dir, "ccx.log"), "w", encoding="utf-8") as log:
        subprocess.run(["ccx", "-i", "box"], cwd=work_dir, check=True, env=env, stdout=log, stderr=subprocess.STDOUT)
    U, S = read_dat(os.path.join(work_dir, "box.dat"))
    out = extract(case, mesh, book, U, S)
    with open(os.path.join(HERE, f"reference_{case.name}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=0)
    return out


N_FREQ = 24


#: spin rates (rad/s) of the rotating frequency check, about ``z`` (the flap axis) through
#: a hub ``HUB`` m inboard of the clamp; at 100 rad/s the root carries about 37 MPa of tension
OMEGAS = (0.0, 40.0, 70.0, 100.0)
HUB = 2.0


def frequencies_at(omega: float, length: float = 0.6, n_along: int = 48, work_dir: str = "") -> list:
    """Lowest ``N_FREQ`` frequencies (Hz, rotating frame) of the clamped box spinning at
    ``omega`` about ``z`` through ``(-HUB, 0, 0)``: a ``NLGEOM`` static step under ``CENTRIF``,
    then a ``PERTURBATION`` frequency step on its tangent (stress stiffening and the
    centrifugal load's own stiffness, spin softening; no Coriolis terms)."""
    import prism

    mesh = C.box_mesh()
    work_dir = work_dir or tempfile.mkdtemp(prefix="scl_rot_")
    deck = os.path.join(work_dir, "box.inp")
    book = prism.write_deck(mesh, length, n_along, deck, (0, n_along), steps=[], element=ELEMENT)
    with open(deck, encoding="utf-8") as f:
        text = re.sub(r"\*RIGID BODY[^\n]*\n", "", f.read())
    for mid, m in mesh.materials.items():
        text = text.replace(f"*MATERIAL, NAME=M{mid}\n", f"*MATERIAL, NAME=M{mid}\n*DENSITY\n{m.rho!r}\n")
    text += f"*BOUNDARY\n{book['ref']}, 1, 3, 0.0\n{book['rot']}, 1, 3, 0.0\n"
    if omega:
        text += (f"*STEP, NLGEOM\n*STATIC\n*DLOAD\nEALL, CENTRIF, {_fmt(omega ** 2)}, {_fmt(-HUB)}, 0.0, 0.0, "
                 f"0.0, 0.0, 1.0\n*END STEP\n*STEP, PERTURBATION\n*FREQUENCY\n{N_FREQ}\n*END STEP\n")
    else:
        text += f"*STEP\n*FREQUENCY\n{N_FREQ}\n*END STEP\n"
    with open(deck, "w", encoding="utf-8") as f:
        f.write(text)
    with open(os.path.join(work_dir, "ccx.log"), "w", encoding="utf-8") as log:
        subprocess.run(["ccx", "-i", "box"], cwd=work_dir, check=True, env=prism.ccx_env(), stdout=log,
                       stderr=subprocess.STDOUT)
    with open(os.path.join(work_dir, "box.dat"), encoding="utf-8") as f:
        dat = f.read()
    block = dat.split("E I G E N V A L U E   O U T P U T")[-1]
    return [float(ln.split()[3]) for ln in block.splitlines()
            if re.match(r"\s+\d+\s+[-\d.E+]+\s+[-\d.E+]+\s+[-\d.E+]+", ln)][:N_FREQ]


def run_rotating_frequencies() -> Dict:
    """Frequencies at each of ``OMEGAS``; writes ``reference_frequencies_rotating.json``."""
    out = {"element": ELEMENT, "length": 0.6, "n_along": 48, "hub": HUB, "axis": [0.0, 0.0, 1.0],
           "omegas": list(OMEGAS), "frequencies_hz": [frequencies_at(w) for w in OMEGAS]}
    with open(os.path.join(HERE, "reference_frequencies_rotating.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    return out


def run_frequencies(length: float = 0.6, n_along: int = 48, work_dir: str = "") -> Dict:
    """The lowest ``N_FREQ`` natural frequencies of the clamped box (free tip), ``C3D20``.
    Writes ``reference_frequencies.json``."""
    import prism

    mesh = C.box_mesh()
    work_dir = work_dir or tempfile.mkdtemp(prefix="scl_freq_")
    deck = os.path.join(work_dir, "box.inp")
    book = prism.write_deck(mesh, length, n_along, deck, (0, n_along), steps=[], element=ELEMENT)
    with open(deck, encoding="utf-8") as f:
        text = re.sub(r"\*RIGID BODY[^\n]*\n", "", f.read())
    for mid, m in mesh.materials.items():
        text = text.replace(f"*MATERIAL, NAME=M{mid}\n", f"*MATERIAL, NAME=M{mid}\n*DENSITY\n{m.rho!r}\n")
    text += (f"*BOUNDARY\n{book['ref']}, 1, 3, 0.0\n{book['rot']}, 1, 3, 0.0\n"
             f"*STEP\n*FREQUENCY\n{N_FREQ}\n*END STEP\n")
    with open(deck, "w", encoding="utf-8") as f:
        f.write(text)
    import prism

    env = prism.ccx_env()
    with open(os.path.join(work_dir, "ccx.log"), "w", encoding="utf-8") as log:
        subprocess.run(["ccx", "-i", "box"], cwd=work_dir, check=True, env=env, stdout=log, stderr=subprocess.STDOUT)
    with open(os.path.join(work_dir, "box.dat"), encoding="utf-8") as f:
        dat = f.read()
    block = dat.split("E I G E N V A L U E   O U T P U T")[1]
    freqs = [float(ln.split()[3]) for ln in block.splitlines()
             if re.match(r"\s+\d+\s+[-\d.E+]+\s+[-\d.E+]+\s+[-\d.E+]+", ln)][:N_FREQ]
    out = {"element": ELEMENT, "length": length, "n_along": n_along, "frequencies_hz": freqs}
    with open(os.path.join(HERE, "reference_frequencies.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    return out


if __name__ == "__main__":
    if sys.argv[1:] == ["frequencies"]:
        print(run_frequencies()["frequencies_hz"])
        sys.exit(0)
    if sys.argv[1:] == ["rotating"]:
        r = run_rotating_frequencies()
        for w, f in zip(r["omegas"], r["frequencies_hz"]):
            print(w, np.round(f[:8], 2))
        sys.exit(0)
    names = sys.argv[1:] or list(C.CASES)
    for name in names:
        r = run_case(C.CASES[name])
        tip = r["layers"][-1]
        print(name, "applied", np.round(r["applied_resultants"], 3), "tip", {k: f"{v:.4e}" for k, v in tip.items()})
