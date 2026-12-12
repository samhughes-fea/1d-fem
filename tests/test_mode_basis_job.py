"""Mode-basis beams from job files: ``[basis]`` in ``element_section.txt`` (R23 step 3, E2).

A cantilever of ``LinearGeneralisedModeBeamElement3D`` on a 2D box section, run through
``process_job``. With the beam basis and the warping free at the root it matches the Timoshenko element on
the same section; a clamp that holds every field is stiffer;
the solid GBT and spectral bases, which add the section's own restrained fields, are no
stiffer. The job refuses bases on thin-walled sections and two bases on one section.
"""

from __future__ import annotations

import csv
import logging
import os
import sys

import numpy as np
import pytest

asm = pytest.importorskip("anisotropic_section_model")
if "mode_basis" not in getattr(asm.section_analysis.SectionAnalysis, "__dataclass_fields__", {}):
    pytest.skip("the section provider has no mode_basis (contract 3.5)", allow_module_level=True)

from onedfem.pre_processing.parsing.element_section_parser import (  # noqa: E402
    parse_element_section_bases,
    parse_element_section_modes,
)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "examples", "_shared"))
import thin_walled_jobs as common  # noqa: E402

MB = "LinearGeneralisedModeBeamElement3D"
TIM = "LinearTimoshenkoBeamElement3D"
N_EL = 16
L = 8.0
TIP = [100.0, 300.0, 500.0, 200.0, 50.0, 80.0]


def _box_section():
    b, h, t = 0.3, 0.12, 2e-3
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [(1, 1, 2, 1), (2, 2, 3, 1), (3, 3, 4, 1), (4, 4, 1, 1)]
    mat = {1: common.Material(70e9, 70e9, 26.9e9, 0.3, 26.9e9, 26.9e9, 2700.0)}
    return common.SectionSpec(pts, walls, mat, {1: [(1, 0.0, t)]}, n_sub=4)


@pytest.fixture(scope="module")
def box_mesh():
    from anisotropic_section_model.solid.mesh import SectionMesh

    tw = common.build_analysis(_box_section())
    return SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=6)


def _write(jd, etype, mesh, section_rows=None, supports=("Q*",)):
    from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d

    spec = common.CantileverSpec(L, N_EL, etype, _box_section(), tip_load=TIP)
    common.write_job(jd, spec)
    for f in ("section_geometry.txt", "laminate.txt"):
        os.remove(os.path.join(jd, f))
    write_section_mesh_2d(os.path.join(jd, "section_mesh_2d.txt"), {1: mesh})
    if section_rows is not None:
        with open(os.path.join(jd, "element_section.txt"), "w", encoding="utf-8") as f:
            f.write(section_rows)
    dofs = list(common.STANDARD_DOFS) + list(supports)
    with open(os.path.join(jd, "prescribed_displacement.txt"), "w", encoding="utf-8") as f:
        f.write("[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n")
        f.writelines(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(dofs))


def _rows(basis, modes):
    return ("[Element_Section]\n[element_id] [section_id] [basis] [modes]\n"
            + "".join(f"{e} 1 {basis} {modes}\n" for e in range(N_EL)))


def _run(tmp_path, name, etype, mesh, section_rows=None, supports=("Q*",)):
    from onedfem.workflow_orchestrator.run_job import process_job

    jd = str(tmp_path / "jobs" / name)
    _write(jd, etype, mesh, section_rows, supports)
    res = common.results_dir(str(tmp_path / "res" / name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(N_EL + 1, -1)


def test_parser_reads_the_basis_column(tmp_path):
    p = tmp_path / "element_section.txt"
    p.write_text("[Element_Section]\n[element_id] [section_id] [basis] [modes]\n0 1 spectral 4\n1 1 BEAM 0\n")
    assert parse_element_section_modes(str(p)) == {0: (1, 4, 0), 1: (1, 0, 0)}
    assert parse_element_section_bases(str(p)) == {0: "spectral", 1: "beam"}
    p.write_text("[Element_Section]\n[element_id] [section_id] [modes]\n0 1 2\n")
    assert parse_element_section_bases(str(p)) == {0: None}
    p.write_text("[Element_Section]\n[element_id] [section_id] [basis] [modes]\n0 1 gbt 4\n")
    with pytest.raises(ValueError, match="basis"):
        parse_element_section_bases(str(p))


def test_beam_basis_job_matches_timoshenko(tmp_path, box_mesh):
    """Warping free at the root (only the six plane-section motions held), as the Timoshenko beam."""
    tim = _run(tmp_path, "tim", TIM, box_mesh, supports=())[-1, :6]
    mb = _run(tmp_path, "beam", MB, box_mesh, _rows("beam", 0), supports=())
    assert mb.shape[1] > 6                                  # the basis' warping amplitudes are DOFs
    np.testing.assert_allclose(mb[-1, :6], tim, rtol=2e-3, atol=2e-3 * np.abs(tim).max())


def test_a_clamp_holding_every_field_is_stiffer(tmp_path, box_mesh):
    free = _run(tmp_path, "free", MB, box_mesh, _rows("beam", 0), supports=())[-1, :6]
    clamp = _run(tmp_path, "clamp", MB, box_mesh, _rows("beam", 0))[-1, :6]
    assert abs(clamp[2]) < abs(free[2]) and abs(clamp[3]) < abs(free[3])


def test_a_row_without_a_basis_column_takes_the_beam_basis(tmp_path, box_mesh):
    rows = "[Element_Section]\n[element_id] [section_id]\n" + "".join(f"{e} 1\n" for e in range(N_EL))
    plain = _run(tmp_path, "plain", MB, box_mesh, rows)
    beam = _run(tmp_path, "beam", MB, box_mesh, _rows("beam", 0))
    np.testing.assert_allclose(plain, beam, rtol=1e-12, atol=1e-15)


@pytest.mark.parametrize("basis, modes", [("solid_gbt", 2), ("spectral", 4)])
def test_richer_bases_are_no_stiffer(tmp_path, box_mesh, basis, modes):
    beam = _run(tmp_path, "beam", MB, box_mesh, _rows("beam", 0), supports=())[-1, :6]
    rich = _run(tmp_path, basis, MB, box_mesh, _rows(basis, modes), supports=())
    w = np.array([TIP[1], TIP[2], TIP[3]])
    work = lambda u: float(np.dot(w, u[[1, 2, 3]]))          # noqa: E731  tip loads' work (F_x tiny)
    assert work(rich[-1, :6]) >= work(beam) * (1.0 - 1e-6)
    assert work(rich[-1, :6]) <= work(beam) * 1.05           # end layers only at L = 8 m


def test_refusals(tmp_path, box_mesh):
    from onedfem.pre_processing.section_job import attach_section_analyses

    jd = str(tmp_path / "two")
    _write(jd, MB, box_mesh, "[Element_Section]\n[element_id] [section_id] [basis] [modes]\n"
           + "".join(f"{e} 1 {'beam' if e else 'spectral'} {0 if e else 4}\n" for e in range(N_EL)))
    ed = {"ids": np.arange(N_EL), "types": np.array([MB] * N_EL),
          "connectivity": np.column_stack([np.arange(N_EL), np.arange(1, N_EL + 1)])}
    with pytest.raises(ValueError, match="two mode bases"):
        attach_section_analyses(jd, ed)
    jd = str(tmp_path / "tim")
    _write(jd, MB, box_mesh, _rows("beam", 0))
    with pytest.raises(ValueError, match="carries no mode basis"):
        attach_section_analyses(jd, {**ed, "types": np.array([TIM] * N_EL)})
    jd = str(tmp_path / "thin")
    common.write_job(jd, common.CantileverSpec(L, N_EL, MB, _box_section(), tip_load=TIP))
    with open(os.path.join(jd, "element_section.txt"), "w", encoding="utf-8") as f:
        f.write(_rows("beam", 0))
    with pytest.raises(ValueError, match="need 2D sections"):
        attach_section_analyses(jd, ed)


# --------------------------------------------------------------------------- #
# mode_basis_support.txt: clamp, warping_free, diaphragm and fork (support frames)

def _write_supports(jd, rows):
    with open(os.path.join(jd, "mode_basis_support.txt"), "w", encoding="utf-8") as f:
        f.write("[Mode_Basis_Support]\n[node_id] [kind]\n" + "".join(f"{n} {k}\n" for n, k in rows))


def _run_supported(tmp_path, name, mesh, basis, modes, rows, tip=TIP):
    from onedfem.workflow_orchestrator.run_job import process_job

    jd = str(tmp_path / "jobs" / name)
    _write(jd, MB, mesh, _rows(basis, modes), supports=())       # UX ... RZ held at the root
    with open(os.path.join(jd, "point_load.txt"), "w", encoding="utf-8") as f:
        f.write("[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
                f"{L} 0 0 " + " ".join(f"{v:.9g}" for v in tip) + "\n")
    _write_supports(jd, rows)
    res = common.results_dir(str(tmp_path / "res" / name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(N_EL + 1, -1)


@pytest.fixture(scope="module")
def gbt_basis(box_mesh):
    from anisotropic_section_model.section_analysis import SectionAnalysis
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    return SectionAnalysis.from_solid(SolidSectionAnalysis(box_mesh), 1, mode_basis="solid_gbt",
                                      mode_basis_modes=2).mode_basis


@pytest.mark.parametrize("kind", ["diaphragm", "fork"])
def test_support_frame_holds_exactly_the_providers_rows(gbt_basis, kind):
    from onedfem.pre_processing.mode_basis_supports import support_frame

    Q, holds = support_frame(gbt_basis, kind)
    n = gbt_basis.n
    e = n - 6
    np.testing.assert_allclose(Q.T @ Q, np.eye(e), atol=1e-12)
    R = gbt_basis.support_rows(kind)
    held_extra = [h - 6 for h in holds if h >= 6]
    held_plane = [h for h in holds if h < 6]
    rng = np.random.default_rng(1)
    for _ in range(5):                             # any z with the held coordinates zero satisfies R q = 0
        z = rng.standard_normal(e)
        z[held_extra] = 0.0
        q = np.zeros(n)
        q[6:] = Q @ z
        q[[j for j in range(6) if j not in held_plane]] = rng.standard_normal(6 - len(held_plane))
        assert np.abs(R @ q).max() < 1e-9 * np.abs(R).max() * np.abs(q).max()
    assert len(held_extra) + len(held_plane) >= np.linalg.matrix_rank(R, tol=1e-10 * np.abs(R).max())


def test_supports_order_the_root_stiffness(tmp_path, box_mesh):
    """With the six plane-section motions held at the root: warping_free <= diaphragm <= clamp in
    stiffness; the file's clamp is the Q* clamp."""
    tip = [0.0, 0.0, 0.0, 500.0, 0.0, 0.0]                  # torque: distortion and warping both act
    run = lambda k: _run_supported(tmp_path, k, box_mesh, "solid_gbt", 2, [(0, k)], tip)  # noqa: E731
    free, diaph, clamp = run("warping_free"), run("diaphragm"), run("clamp")
    assert free[-1, 3] >= diaph[-1, 3] * (1 - 1e-9) >= clamp[-1, 3] * (1 - 1e-9)
    assert clamp[-1, 3] < free[-1, 3]
    qstar = _run(tmp_path, "qstar", MB, box_mesh, _rows("solid_gbt", 2))
    assert np.abs(qstar[-1, 3] - _run_supported(tmp_path, "clamp_tip", box_mesh, "solid_gbt", 2,
                                                [(0, "clamp")])[-1, 3]) < 1e-6 * abs(qstar[-1, 3])
    # The same clamp two ways: Q* removes the amplitudes, the file holds them with the 1e36 penalty.
    # They agree to the solve's round-off on a penalty-scaled matrix, which varies between runs and
    # BLAS threads (1.7e-8 to 1.2e-7 seen), so the bound is 1e-6, still far below any modelling term.


def test_a_rib_at_mid_span_restrains_distortion(tmp_path, box_mesh):
    tip = [0.0, 0.0, 0.0, 500.0, 0.0, 0.0]
    plain = _run_supported(tmp_path, "norib", box_mesh, "solid_gbt", 2, [(0, "clamp")], tip)
    rib = _run_supported(tmp_path, "rib", box_mesh, "solid_gbt", 2, [(0, "clamp"), (N_EL // 2, "diaphragm")], tip)
    assert rib[-1, 3] <= plain[-1, 3] * (1 + 1e-9)
    from onedfem.pre_processing.mode_basis_supports import support_frame
    from anisotropic_section_model.section_analysis import SectionAnalysis
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    mb = SectionAnalysis.from_solid(SolidSectionAnalysis(box_mesh), 1, mode_basis="solid_gbt",
                                    mode_basis_modes=2).mode_basis
    Q, holds = support_frame(mb, "diaphragm")
    z = rib[N_EL // 2]
    assert np.abs(z[holds]).max() == 0.0
    q = np.concatenate([z[:6], Q @ z[6:]])
    R = mb.support_rows("diaphragm")
    assert np.abs(R @ q).max() <= 1e-9 * max(np.abs(q).max(), 1e-30) * np.abs(R).max()


def test_mode_basis_support_file_refusals(tmp_path, box_mesh):
    from onedfem.pre_processing.mode_basis_supports import parse_mode_basis_support

    p = tmp_path / "s.txt"
    p.write_text("[Mode_Basis_Support]\n[node_id] [kind]\n0 hinge\n")
    with pytest.raises(ValueError, match="kind"):
        parse_mode_basis_support(str(p))
    p.write_text("[Mode_Basis_Support]\n[node_id] [kind]\n0 fork\n0 clamp\n")
    with pytest.raises(ValueError, match="Duplicate"):
        parse_mode_basis_support(str(p))


def test_mesh_check_flags_elements_longer_than_a_quarter_decay_length(tmp_path, box_mesh):
    from onedfem.pre_processing.mode_basis_supports import mesh_warnings
    from onedfem.pre_processing.section_job import attach_section_analyses

    jd = str(tmp_path / "spec")
    _write(jd, MB, box_mesh, _rows("spectral", 4))
    ed = {"ids": np.arange(N_EL), "types": np.array([MB] * N_EL),
          "connectivity": np.column_stack([np.arange(N_EL), np.arange(1, N_EL + 1)])}
    ed = attach_section_analyses(jd, ed)
    x = np.linspace(0.0, L, N_EL + 1)
    grid = {"coordinates": np.column_stack([x, 0 * x, 0 * x])}
    msgs = mesh_warnings(ed, grid, {0})
    assert len(msgs) == 1 and "element 0" in msgs[0]          # 0.5 m elements, decay lengths of centimetres
    fine = {"coordinates": np.column_stack([x * 1e-3, 0 * x, 0 * x])}
    assert mesh_warnings(ed, fine, {0}) == []
