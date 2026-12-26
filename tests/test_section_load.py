"""Loads on the mesh of a 2D section, on every field of a mode basis (``section_load.txt``, R25, E4c).

The resultants are checked against the loads themselves, self-weight against the same line
load on the plane-section motions, an end load by the absence of an end effect, and an
eccentric load on one web against a 3D solid model of the box.
"""

from __future__ import annotations

import csv
import json
import logging
import os

import numpy as np
import pytest

asm = pytest.importorskip("anisotropic_section_model")

import inspect  # noqa: E402

from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402

if "modes" not in inspect.signature(SolidSectionAnalysis.point_stresses).parameters:
    pytest.skip("the section provider recovers no mode-basis states", allow_module_level=True)

import test_mode_basis_job as job  # noqa: E402

from onedfem.pre_processing.parsing.section_load_parser import parse_section_load_file  # noqa: E402
from onedfem.pre_processing.section_loads import section_loads_per_element  # noqa: E402

BOX = "[y_min] [y_max] [z_min] [z_max]"
FORCE = f"[Section_Force]\n[element_id] {BOX} [F_x] [F_y] [F_z]\n"
PRESSURE = f"[Section_Pressure]\n[element_id] {BOX} [p]\n"
GRAVITY = "[Section_Gravity]\n[element_id] [g_x] [g_y] [g_z]\n"
END = "[Section_End_Load]\n[node_id] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
AREA = 2 * (0.3 + 0.12) * 2e-3


def _mesh(elements_along):
    from anisotropic_section_model.solid.mesh import SectionMesh

    tw = job.common.build_analysis(job._box_section())
    return SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=elements_along)


@pytest.fixture(scope="module")
def mesh():
    return _mesh(6)


@pytest.fixture(scope="module")
def fine_mesh():
    return _mesh(24)


def _solve(tmp_path, monkeypatch, name, mesh, basis, section_load, length=job.L, n_el=job.N_EL, point=None, line=None,
           supports=("Q*",)):
    """Nodal amplitudes and result directory of a cantilever under the given loads only."""
    from onedfem.workflow_orchestrator.run_job import process_job

    monkeypatch.setattr(job, "L", length)
    monkeypatch.setattr(job, "N_EL", n_el)
    jd = str(tmp_path / "jobs" / name)
    job._write(jd, job.MB, mesh, job._rows(*basis), supports)
    with open(os.path.join(jd, "point_load.txt"), "w", encoding="utf-8") as f:
        f.write("[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
                f"{length} 0 0 " + " ".join(repr(float(v)) for v in (point or [0.0] * 6)) + "\n")
    if line is not None:
        with open(os.path.join(jd, "distributed_load.txt"), "w", encoding="utf-8") as f:
            f.write("[Distributed load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n")
            f.writelines(f"{x} 0 0 " + " ".join(repr(float(v)) for v in line) + "\n" for x in (0.0, length))
    if section_load:
        with open(os.path.join(jd, "section_load.txt"), "w", encoding="utf-8") as f:
            f.write(section_load)
    res = job.common.results_dir(str(tmp_path / "res" / name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(n_el + 1, -1), str(tmp_path / "res" / name)


def _stresses(res, n_el):
    path = os.path.join(res, "secondary_results", "section_stresses", "section_stresses.csv")
    cols = ["sigma_xx", "sigma_yy", "sigma_zz", "tau_yz", "tau_xz", "tau_xy"]
    with open(path, newline="", encoding="utf-8") as f:
        return np.array([[float(r[c]) for c in cols] for r in csv.DictReader(f)]).reshape(n_el, -1, 6)


def _loads(tmp_path, mesh, text, etype=job.MB):
    p = tmp_path / "section_load.txt"
    p.write_text(text, encoding="utf-8")
    return section_loads_per_element([0, 1], parse_section_load_file(str(p)), [[0, 1], [1, 2]], {0: 1, 1: 1},
                                     {1: SolidSectionAnalysis(mesh)}, {0: etype, 1: etype})


def _resultant(mesh, f):
    f = np.asarray(f).reshape(-1, 3)
    y, z = np.asarray(mesh.nodes).T
    return np.r_[f.sum(axis=0), y @ f[:, 2] - z @ f[:, 1], z @ f[:, 0], -y @ f[:, 0]]


def test_the_nodal_forces_have_the_loads_resultants(tmp_path, mesh):
    first, last = _loads(tmp_path, mesh, FORCE + "0 0.148 inf -0.059 0.059 10.0 0.0 -1200.0\n"
                         + PRESSURE + "1 -inf inf 0.0605 inf 500.0\n" + GRAVITY + "1 0.0 0.0 -9.81\n"
                         + END + "0 100.0 300.0 500.0 200.0 50.0 80.0\n2 0 0 7 0 0 0\n2 0 0 3 0 0 0\n")
    y = 0.15
    np.testing.assert_allclose(_resultant(mesh, first.line), [10.0, 0.0, -1200.0, -1200.0 * y, 0.0, -10.0 * y],
                               rtol=1e-4, atol=1e-8)
    np.testing.assert_allclose(_resultant(mesh, first.ends[0]), [100.0, 300.0, 500.0, 200.0, 50.0, 80.0], rtol=1e-6)
    # pressure on the top face (outer width: the wall and half a wall each side) and the weight
    mass = 2700.0 * sum(q.weight for q in mesh.quadrature_points())
    got = _resultant(mesh, last.line)
    assert got[2] == pytest.approx(-500.0 * float(np.ptp(np.asarray(mesh.nodes)[:, 0])) - 9.81 * mass, rel=1e-9)
    np.testing.assert_allclose(_resultant(mesh, last.ends[1]), [0, 0, 10.0, 0, 0, 0], atol=1e-6)


@pytest.mark.parametrize("text, message", [
    (FORCE + "0 5 6 5 6 0 0 1\n", "no section element"),
    (PRESSURE + "0 5 6 5 6 1\n", "no outline edge"),
    (GRAVITY + "7 0 0 -9.81\n", "unknown element 7"),
    (END + "9 0 0 1 0 0 0\n", "node 9"),
    (GRAVITY + "0 0 -9.81\n", "expected 4 columns"),
    ("[Section_Gravity]\n[element_id] [g_x]\n0 1\n", "sub-header"),
    ("0 1 2\n", "outside any known block"),
])
def test_bad_rows_are_named(tmp_path, mesh, text, message):
    with pytest.raises(ValueError, match=message):
        _loads(tmp_path, mesh, text)


@pytest.mark.parametrize("etype", [job.TIM, "CorotationalGeneralisedModeBeamElement3D"])
def test_other_elements_are_refused(tmp_path, mesh, etype):
    with pytest.raises(ValueError, match="takes loads on"):
        _loads(tmp_path, mesh, GRAVITY + "0 0 0 -9.81\n", etype)


def test_self_weight_of_a_slender_beam(tmp_path, monkeypatch, mesh):
    """Spread over the material or as a line load on the plane-section motions: one deflection."""
    g = [0.0, -3.0, -9.81]
    rows = GRAVITY + "".join(f"{e} " + " ".join(map(str, g)) + "\n" for e in range(job.N_EL))
    w, _ = _solve(tmp_path, monkeypatch, "weight", mesh, ("beam", 0), rows)
    q = [2700.0 * AREA * v for v in g] + [0.0] * 3
    ref, _ = _solve(tmp_path, monkeypatch, "line", mesh, ("beam", 0), "", line=q)
    np.testing.assert_allclose(w[-1, 1:3], ref[-1, 1:3], rtol=2e-3)


def test_an_end_load_has_no_end_effect(tmp_path, monkeypatch, mesh):
    """Its traction is the interior's, so the tip carries the Saint-Venant stresses; the same
    torque on the plane-section motions alone distorts the tip."""
    n = job.N_EL
    _, a = _solve(tmp_path, monkeypatch, "end", mesh, ("solid_gbt", 2), END + f"{n} 0 0 0 200.0 0 0\n", length=2.0)
    _, b = _solve(tmp_path, monkeypatch, "point", mesh, ("solid_gbt", 2), "", length=2.0, point=[0, 0, 0, 200.0, 0, 0])
    s, p = _stresses(a, n), _stresses(b, n)
    ref = np.array([q.stress for q in SolidSectionAnalysis(mesh).point_stresses([0, 0, 0, 0, 0, 200.0])])
    end, point = (np.abs(x - ref).max(axis=(1, 2)) / np.abs(ref).max() for x in (s, p))
    assert end[-1] < 0.03 and end[-1] == end.min()         # only the root's end layer is left, dying out
    assert point[-1] > 5.0


def _solid_tip():
    path = os.path.join(job.HERE, "..", "validation", "short_cantilever_modes", "reference_web_load.json")
    with open(path, encoding="utf-8") as f:
        return json.load(f)["layers"][-1]


def test_a_load_on_one_web_distorts_the_box_as_the_solid_model(tmp_path, monkeypatch, fine_mesh):
    """1.2 m cantilever, 1200 N/m down on the right web. The 3D values (C3D20) are the tip's in
    ``validation/short_cantilever_modes/reference_web_load.json``."""
    mesh, n = fine_mesh, 24
    rows = FORCE + "".join(f"{e} 0.148 inf -0.059 0.059 0 0 -1200.0\n" for e in range(n))
    U, _ = _solve(tmp_path, monkeypatch, "web", mesh, ("solid_gbt", 4), rows, length=1.2, n_el=n)
    from anisotropic_section_model.section_analysis import SectionAnalysis

    from onedfem.sections import from_provider

    mb = from_provider(SectionAnalysis.from_solid(SolidSectionAnalysis(mesh), mode_basis="solid_gbt",
                                                  mode_basis_modes=4)).mode_basis
    tip = (np.asarray(mb.fields) @ U[-1]).reshape(-1, 3)
    nodes = np.asarray(mesh.nodes)

    def corner(y, z):                                      # mean of the wall's two faces at the mid-line corner
        d = np.linalg.norm(nodes - (y, z), axis=1)
        return tip[d < 1.6e-3].mean(axis=0)

    c = [corner(y, z) for y, z in ((-0.15, -0.06), (0.15, -0.06), (0.15, 0.06), (-0.15, 0.06))]
    e = np.array([0.3, 0.12]) / np.hypot(0.3, 0.12)
    chi = 0.5 * ((c[2] - c[0])[1:] @ e - (c[3] - c[1])[1:] @ (e * (-1, 1)))
    ref = _solid_tip()
    assert chi == pytest.approx(ref["chi"], rel=0.04)
    assert np.mean(c, axis=0)[2] == pytest.approx(ref["w"], rel=0.04)


class _Loaded:
    """An element as the layup sensitivities see it: a section line load, end loads, or neither.

    A stand-in, because only mode-basis elements take ``section_load.txt`` and the layup
    sensitivities refuse that element type by name before they look at its loads: the check
    guards the day mode-basis elements get layup sensitivities."""

    def __init__(self, line=None, ends=None):
        self.element_id, self._section_line, self._section_ends, self.thermal_load = 3, line, ends or {}, None


@pytest.mark.parametrize("el", [_Loaded(line=np.ones(4)), _Loaded(ends={0: np.ones(4)})])
def test_layup_sensitivities_under_a_section_load_are_refused(el):
    from onedfem.post_processing.sensitivity.layup_sensitivity import _refuse_layup_load

    with pytest.raises(NotImplementedError, match="element 3: layup sensitivities under section_load.txt"):
        _refuse_layup_load(el)
    _refuse_layup_load(_Loaded())       # no section load: nothing to refuse

