"""Blade beam jobs written from an implicit-geometry-kernel loft (``blade_beam_job``).

Shell reference: shell-fem 0.1 (then shell-fem), ``BladeBuilder.from_geometry`` on the same
lofts (curved Quad8 FSDT shells on the wall mid-surfaces), root clamped, tip loads through
a rigid tip diaphragm at the pitch axis. ``SHELL_TIP`` holds the tip reference-node
displacements, blade frame.
"""

from __future__ import annotations

import csv
import logging
import os

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.mesh import section_solid_mesh  # noqa: E402

from onedfem.pre_processing.parsing.region_laminate_parser import region_laminates  # noqa: E402
from onedfem.interfaces.blade.blade_beam_job import (  # noqa: E402
    b_to_job, blade_beam_job, blade_to_job, job_to_b, job_to_blade)
from anisotropic_section_model.thin_walled import WallLaminate  # noqa: E402
from _lcm_plies import ply_material, ply  # noqa: E402

GLASS = ply_material(E1=38.6e9, E2=8.27e9, G12=4.14e9, nu12=0.26, G13=4.14e9, G23=3.063e9, rho=1800.0)
CARBON = ply_material(E1=181e9, E2=10.3e9, G12=7.17e9, nu12=0.28, G13=7.17e9, G23=3.679e9, rho=1600.0)


def lam(mat, angles, t=0.5e-3):
    return WallLaminate([ply(mat, a, t) for a in angles])


LAMS = {"skin": lam(GLASS, [0, 45, -45, -45, 45, 0]), "web": lam(GLASS, [45, -45, -45, 45]), "cap": lam(CARBON, [0] * 16)}
AF = Airfoil.naca4("0024")


def geometry(stations):
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="pinch")


def run(job, tmp_path):
    from onedfem.workflow_orchestrator.run_job import process_job

    res = str(tmp_path / (os.path.basename(job.job_dir) + "_results"))
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub), exist_ok=True)
    logging.getLogger().setLevel(logging.WARNING)
    process_job(job.job_dir, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(job.nodes.shape[0], -1)


def test_axes():
    v = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    np.testing.assert_array_equal(blade_to_job(v), [3, 1, 2, 6, 4, 5])
    np.testing.assert_array_equal(job_to_blade(blade_to_job(v)), v)
    # right handed: blade x cross y = z maps to job Y cross Z = X
    np.testing.assert_array_equal(np.cross(blade_to_job([1, 0, 0]), blade_to_job([0, 1, 0])), blade_to_job([0, 0, 1]))


def test_b_axes():
    """B is the kernel's Cartesian order with x and y swapped, a reflection: moments change sign."""
    v = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    np.testing.assert_array_equal(b_to_job(v), [3, 2, 1, -6, -5, -4])
    np.testing.assert_array_equal(job_to_b(b_to_job(v)), v)
    swapped = v[[1, 0, 2, 4, 3, 5]] * [1, 1, 1, -1, -1, -1]  # the same vector in the Cartesian order
    np.testing.assert_array_equal(blade_to_job(swapped), b_to_job(v))
    # a moment r x F in B is the same physical moment in job axes
    rng = np.random.default_rng(3)
    r, f = rng.normal(size=3), rng.normal(size=3)
    m_job = b_to_job(np.concatenate([f, np.cross(r, f)]))[3:]
    np.testing.assert_allclose(m_job, np.cross(b_to_job(r), b_to_job(f)), atol=1e-12)


@pytest.mark.slow
def test_straight_loft_matches_a_hand_written_job(tmp_path):
    """A prismatic, untwisted loft gives the job one would write by hand from its section."""
    from onedfem.pre_processing.parsing.laminate_parser import parse_laminate_file
    from onedfem.pre_processing.parsing.section_geometry_parser import parse_section_geometry_file
    from onedfem.interfaces.blade.thin_walled_sections import thin_walled_from_cut
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(4.0, 1.0, AF, pitch_axis=0.3)])
    F = 1000.0
    job = blade_beam_job(str(tmp_path / "blade"), geo, LAMS, 4, loads={4.0: blade_to_job([0.0, F, 0, 0, 0, 0])})
    assert not os.path.exists(os.path.join(job.job_dir, "precurvature.txt"))
    np.testing.assert_allclose(job.nodes, np.column_stack([np.linspace(0, 4, 5), np.zeros(5), np.zeros(5)]))
    # the files hold the cut's section exactly
    direct = thin_walled_from_cut(geo.section_at(0.5), region_laminates(LAMS))
    lams = parse_laminate_file(os.path.join(job.job_dir, "laminate.txt"))
    secs = parse_section_geometry_file(os.path.join(job.job_dir, "section_geometry.txt"), lams.keys())
    assert len(secs) == 4
    K_file = ThinWalledSectionAnalysis(secs[1], lams).classical_stiffness
    np.testing.assert_allclose(K_file, direct.analysis().classical_stiffness, rtol=1e-12, atol=1e-6)
    # the hand-written job: examples/_shared/thin_walled_jobs.py's cantilever with the same section
    import sys

    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "examples", "_shared"))
    import thin_walled_jobs as common

    mats, mat_id, plies = {}, {}, {}
    for lid, lam_ in direct.laminates.items():
        rows = []
        for p in lam_.plies:
            if p.material not in mat_id:
                mat_id[p.material] = len(mat_id) + 1
                m = p.material
                mats[mat_id[p.material]] = common.Material(m.elastic.E1, m.elastic.E2, m.elastic.G12, m.elastic.v12, m.elastic.G13,
                                                         m.elastic.G23, m.density)
            rows.append((mat_id[p.material], p.angle, p.thickness))
        plies[lid] = rows
    sec = direct.section
    spec = common.CantileverSpec(4.0, 4, "LinearTimoshenkoBeamElement3D", common.SectionSpec(
        {pid: tuple(p) for pid, p in sec.points.items()}, [(w.wall_id, w.start, w.end, w.laminate_id) for w in sec.walls],
        mats, plies, offsets={lid: lam_.offset for lid, lam_ in direct.laminates.items() if lam_.offset}),
        tip_load=[0, 0, F, 0, 0, 0])
    hand = common.run(spec, str(tmp_path / "hand"), "hand").U
    U = run(job, tmp_path)
    # common.py writes 9 significant digits
    np.testing.assert_allclose(U, hand, rtol=1e-7, atol=1e-11 * np.abs(hand).max())
    assert U[-1, 2] > 0.0                         # flap load lifts the tip


def test_prebent_swept_nodes_follow_the_offsets(tmp_path):
    st = [Station(0.0, 1.0, AF, pitch_axis=0.3), Station(2.0, 1.0, AF, pitch_axis=0.3, offset=(0.05, 0.02)),
          Station(4.0, 1.0, AF, pitch_axis=0.3, offset=(0.15, 0.10))]
    job = blade_beam_job(str(tmp_path / "bent"), geometry(st), LAMS, 4)
    np.testing.assert_allclose(job.nodes[:, 0], [0, 1, 2, 3, 4])
    np.testing.assert_allclose(job.nodes[:, 1], [0, 0.025, 0.05, 0.10, 0.15], atol=1e-12)   # sweep: blade x -> Y
    np.testing.assert_allclose(job.nodes[:, 2], [0, 0.01, 0.02, 0.06, 0.10], atol=1e-12)    # prebend: blade y -> Z
    with open(os.path.join(job.job_dir, "grid.txt"), encoding="utf-8") as f:
        rows = [ln.split() for ln in f.read().splitlines()[2:]]
    np.testing.assert_allclose(np.array(rows, float)[:, 1:], job.nodes, rtol=0, atol=0)
    # sections ride on the pitch axis: the same section as a straight blade's
    straight = blade_beam_job(str(tmp_path / "straight"), geometry([Station(0.0, 1.0, AF, pitch_axis=0.3),
                                                                     Station(4.0, 1.0, AF, pitch_axis=0.3)]), LAMS, 4)
    for sid in (1, 4):
        np.testing.assert_allclose(job.sections[sid].analysis().classical_stiffness,
                                   straight.sections[sid].analysis().classical_stiffness, rtol=1e-9, atol=1e-3)


def test_pretwist_rate_from_the_twist_gradient(tmp_path):
    st = [Station(0.0, 1.0, AF, twist=10.0, pitch_axis=0.3), Station(5.0, 1.0, AF, twist=0.0, pitch_axis=0.3)]
    job = blade_beam_job(str(tmp_path / "twist"), geometry(st), LAMS, 5)
    # nose-up twist falls 2 degrees per metre: the section turns +2 degrees per metre about the span
    np.testing.assert_allclose(job.pretwist, np.radians(2.0), rtol=1e-12)
    from onedfem.pre_processing.parsing.precurvature_parser import parse_precurvature

    k = parse_precurvature(os.path.join(job.job_dir, "precurvature.txt"), np.arange(5))
    np.testing.assert_allclose(k[:, 0], np.radians(2.0), rtol=1e-12)
    # the arc's frame at an element's end turns the section as the geometry does
    from onedfem.pre_processing.element_library.element_frame import arc_geometry

    arc = arc_geometry(job.nodes[0], job.nodes[1], k[0])
    R = arc.R_mid.T @ arc.R1
    turn = np.degrees(np.arctan2(R[2, 1], R[1, 1]))
    assert turn == pytest.approx(-(job.twist[1] - (job.twist[0] + job.twist[1]) / 2), abs=1e-9)


# shell-fem shell (12 x 1260 curved Quad8; 24 spans moves these < 0.1 %),
# blade frame (x, y, z, rx, ry, rz) of the tip reference node under 1 kN or 1 kN m at the tip.
SHELL_TIP = {
    # prismatic, untwisted (chord 1 m, 6 m)
    "prismatic": {"flap": [6.838e-9, 6.764595e-3, 0, 0, 0, -1.750554e-5],
                  "edge": [3.453640e-3, 6.837e-9, 4.222867e-5, 0, 0, 0],
                  "torque": [0, -1.750553e-5, 0, 0, 0, 3.124483e-3]},
    # prismatic, twisted 8 degrees nose up at the root to 0 at the tip
    "twisted": {"flap": [6.648177e-4, 6.701384e-3, 0, 0, 0, 1.724417e-5],
                "edge": [3.582891e-3, 6.648177e-4, 4.241060e-5, 0, 0, 6.534208e-5]},
    # tapered (chord 1.2 m to 0.8 m) and twisted 8 degrees to 0
    "tapered": {"flap": [4.693385e-4, 5.112116e-3, 0, 0, 0, -8.171013e-6],
                "edge": [2.787707e-3, 4.693385e-4, 3.812701e-5, 0, 0, 5.692878e-5]},
}
WINGS = {
    "prismatic": [Station(0.0, 1.0, AF, pitch_axis=0.3), Station(6.0, 1.0, AF, pitch_axis=0.3)],
    "twisted": [Station(0.0, 1.0, AF, twist=8.0, pitch_axis=0.3), Station(6.0, 1.0, AF, pitch_axis=0.3)],
    "tapered": [Station(0.0, 1.2, AF, twist=8.0, pitch_axis=0.3), Station(6.0, 0.8, AF, pitch_axis=0.3)],
}
LOADS = {"flap": [0, 1000.0, 0, 0, 0, 0], "edge": [1000.0, 0, 0, 0, 0, 0], "torque": [0, 0, 0, 0, 0, 1000.0]}


def _tip(wing, case, tmp_path, n=8, **kw):
    job = blade_beam_job(str(tmp_path / f"{wing}_{case}"), geometry(WINGS[wing]), LAMS, n,
                         loads={6.0: blade_to_job(LOADS[case])}, **kw)
    return job_to_blade(run(job, tmp_path)[-1, :6])


@pytest.mark.slow
@pytest.mark.parametrize("case", ["flap", "edge", "torque"])
def test_prismatic_wing_matches_the_shell(case, tmp_path):
    tip, ref = _tip("prismatic", case, tmp_path), SHELL_TIP["prismatic"][case]
    k = {"flap": 1, "edge": 0, "torque": 5}[case]
    assert tip[k] == pytest.approx(ref[k], rel=0.01)


@pytest.mark.slow
@pytest.mark.parametrize("etype", ["LinearReddyBeamElement3D", "LinearLevinsonBeamElement3D"])
def test_third_order_beams_take_a_blade(etype, tmp_path):
    """Every type with ``supports_element_frame`` takes a blade: the third-order beams'
    extra DOFs are clamped at the root, and their flap tip follows the Timoshenko beam's."""
    ref = _tip("prismatic", "flap", tmp_path / "timo")
    tip = _tip("prismatic", "flap", tmp_path / etype, element_type=etype)
    assert tip[1] == pytest.approx(ref[1], rel=0.03)


@pytest.mark.slow
def test_twisted_wing_matches_the_shell(tmp_path):
    """The pretwist rate gives the edge-twist coupling of the twisted wing; without it there is none."""
    flap, edge = _tip("twisted", "flap", tmp_path), _tip("twisted", "edge", tmp_path)
    ref = SHELL_TIP["twisted"]
    assert flap[1] == pytest.approx(ref["flap"][1], rel=0.01)
    assert flap[0] == pytest.approx(ref["flap"][0], rel=0.06)          # edge motion under flap load
    assert edge[0] == pytest.approx(ref["edge"][0], rel=0.01)
    assert edge[5] == pytest.approx(ref["edge"][5], rel=0.03)          # twist under edge load
    plain = _tip("twisted", "edge", tmp_path / "plain", pretwist=False)
    assert abs(plain[5]) < 0.05 * abs(ref["edge"][5])


@pytest.mark.slow
def test_tapered_twisted_wing_against_the_shell(tmp_path):
    """Edgewise within 1 %. Flapwise 3.7 % soft: the beam's shear flexibility ignores the
    share of the shear the tapered (inclined) caps carry, which the shell has."""
    flap, edge = _tip("tapered", "flap", tmp_path), _tip("tapered", "edge", tmp_path)
    ref = SHELL_TIP["tapered"]
    assert edge[0] == pytest.approx(ref["edge"][0], rel=0.01)
    assert edge[5] == pytest.approx(ref["edge"][5], rel=0.06)
    assert 1.0 < flap[1] / ref["flap"][1] < 1.045


@pytest.mark.slow
def test_line_load_on_a_bent_blade(tmp_path):
    """A flapwise line load: a blade bent by a micrometre (rotated elements, line loads spread
    along them) gives the straight blade's tip deflection."""
    straight = [Station(0.0, 1.0, AF, pitch_axis=0.3), Station(4.0, 1.0, AF, pitch_axis=0.3)]
    bent = [Station(0.0, 1.0, AF, pitch_axis=0.3), Station(4.0, 1.0, AF, pitch_axis=0.3, offset=(0.0, 1e-6))]
    q = {0.0: blade_to_job([0, 400.0, 0, 0, 0, 0]), 4.0: blade_to_job([0, 100.0, 0, 0, 0, 0])}
    tips = []
    for name, st in (("straight", straight), ("bent", bent)):
        job = blade_beam_job(str(tmp_path / name), geometry(st), LAMS, 4, line_loads=q)
        tips.append(run(job, tmp_path)[-1, :6])
    assert tips[0][2] > 0.0
    np.testing.assert_allclose(tips[1], tips[0], rtol=1e-4, atol=1e-4 * abs(tips[0][2]))
    with pytest.raises(ValueError, match="cover the blade"):
        blade_beam_job(str(tmp_path / "short"), geometry(straight), LAMS, 4, line_loads={0.0: [0] * 6, 3.0: [0] * 6})


@pytest.mark.slow
def test_two_d_sections(tmp_path):
    """``kind="2d"`` writes layered 2D section meshes; the stiffness is the thin-walled one's within 1.5 %."""
    from anisotropic_section_model.solid.mesh import parse_section_mesh_2d

    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(2.0, 1.0, AF, pitch_axis=0.3)])
    job = blade_beam_job(str(tmp_path / "solid"), geo, LAMS, 1, kind="2d", section_mesher=section_solid_mesh,
                         mesh_options={"element_size": 0.02})
    meshes = parse_section_mesh_2d(os.path.join(job.job_dir, "section_mesh_2d.txt"), {})
    assert set(meshes) == {1}
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    K2 = SolidSectionAnalysis(meshes[1]).classical_stiffness
    Kt = blade_beam_job(str(tmp_path / "tw"), geo, LAMS, 1).sections[1].analysis().classical_stiffness
    for i in (0, 1, 2):
        assert K2[i, i] == pytest.approx(Kt[i, i], rel=0.015)


def _sensitivities(job, tmp_path, tag):
    from onedfem.workflow_orchestrator.run_job import process_job

    res = str(tmp_path / f"{tag}_results")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub), exist_ok=True)
    logging.getLogger().setLevel(logging.WARNING)
    process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "secondary_results", "sensitivity", "layup_sensitivity.csv"), newline="",
              encoding="utf-8") as f:
        return {(r["parameter"], r["response"]): r for r in csv.DictReader(f)}


@pytest.mark.slow
def test_two_d_blade_cut_takes_ply_thickness_sensitivities(tmp_path):
    """A blade cut written to ``section_mesh_2d.txt`` (provider 0.8.0) carries its ply tags and
    node velocities, so ``layup_sensitivity.txt`` takes thicknesses of its skin, web and cap
    plies. The web-ply derivative matches central differences of jobs whose meshes are moved
    by ``+-h V`` (same mesh topology, so the difference is clean)."""
    import shutil

    from onedfem.pre_processing.parsing.laminate_parser import format_laminate_file
    from onedfem.pre_processing.parsing.layup_sensitivity_parser import Response, format_layup_sensitivity_file
    from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d
    from anisotropic_section_model.solid.mesh import SectionMesh
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

    library = {1: LAMS["skin"], 2: LAMS["web"], 3: LAMS["cap"]}
    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(2.0, 1.0, AF, pitch_axis=0.3)])
    job = blade_beam_job(str(tmp_path / "cut"), geo, {"skin": 1, "web": 2, "cap": 3}, 1, kind="2d",
                         section_mesher=section_solid_mesh, library=library, taper=False, mesh_options={"element_size": 0.04},
                         loads={2.0: [0.0, 2e3, 5e3, 1e3, 0.0, 0.0]})
    mesh = job.sections[1]
    assert mesh.laminates == library and mesh.velocities is not None
    with open(os.path.join(job.job_dir, "laminate.txt"), "w", encoding="utf-8") as f:
        f.write(format_laminate_file(library))
    params = [LayupParameter(1, 2, "thickness"), LayupParameter(2, 1, "thickness"), LayupParameter(3, 0, "thickness")]
    with open(os.path.join(job.job_dir, "layup_sensitivity.txt"), "w", encoding="utf-8") as f:
        f.write(format_layup_sensitivity_file(params, [Response("compliance")]))
    with pytest.warns(UserWarning, match=r"^L1\.p3\.thickness: .*PP-004"):            # the skin only
        base = _sensitivities(job.job_dir, tmp_path, "base")
    assert {label for label, _ in base} == {p.label for p in params}
    assert all(float(row["derivative"]) < 0.0 for row in base.values())   # thicker plies, stiffer blade

    prm, h = params[1], 1e-7
    V = mesh.velocities[(prm.laminate_id, prm.ply)]
    values = []
    for sign in (1, -1):
        moved = SectionMesh(mesh.nodes + sign * h * V, mesh.elements, mesh.kinds, mesh.material_ids, mesh.theta,
                            mesh.alpha, mesh.materials, section_id=1, plies=mesh.plies,
                            velocities=mesh.velocities, tie_points=mesh.tie_points)
        d = str(tmp_path / f"moved_{sign}")
        shutil.copytree(job.job_dir, d)
        write_section_mesh_2d(os.path.join(d, "section_mesh_2d.txt"), {1: moved})
        values.append(float(_sensitivities(d, tmp_path, f"moved_{sign}")[prm.label, "compliance"]["response_value"]))
    fd = (values[0] - values[1]) / (2 * h)
    assert float(base[prm.label, "compliance"]["derivative"]) == pytest.approx(fd, rel=1e-4)


def test_pressed_skins_warn_of_their_thickness_derivative():
    """PP-004: only the skin's plies lie face to face at the trailing edge; caps, webs, angles and a
    box meshed from its walls give no warning."""
    import warnings

    from anisotropic_section_model.solid import SectionMesh
    from anisotropic_section_model.thin_walled import LayupParameter, MidlineGeometry, MidlineWall
    from onedfem.interfaces.blade.solid_sections import section_mesh
    from onedfem.post_processing.failure import warn_pressed_thickness

    geo = geometry([Station(z, 1.0, AF, pitch_axis=0.3) for z in (0.0, 2.0)])
    mesh = section_mesh(geo.section_at(1.0), region_laminates({"skin": 1, "web": 2, "cap": 3}), section_solid_mesh,
                        library={1: LAMS["skin"], 2: LAMS["web"], 3: LAMS["cap"]}, element_size=0.04, section_id=7)

    class Section:
        def __init__(self, mesh):
            self.mesh = mesh

    with pytest.warns(UserWarning, match=r"^L1\.p1\.thickness, L1\.p6\.thickness: .*section\(s\) 7,.*PP-004"):
        warn_pressed_thickness([Section(mesh), None], [LayupParameter(1, 0, "thickness"), LayupParameter(1, 5, "thickness"),
                                                       LayupParameter(2, 0, "thickness")])
    corners = {1: (-0.2, -0.1), 2: (0.2, -0.1), 3: (0.2, 0.1), 4: (-0.2, 0.1)}
    box = SectionMesh.from_thin_walled(MidlineGeometry(corners, [MidlineWall(i, i, i % 4 + 1, 1) for i in corners]),
                                       {1: LAMS["skin"]}, elements_along=3)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warn_pressed_thickness([Section(mesh)], [LayupParameter(1, 0, "angle"), LayupParameter(2, 0, "thickness"),
                                                 LayupParameter(3, 0, "thickness")])
        warn_pressed_thickness([Section(box)], [LayupParameter(1, 0, "thickness")])


def test_section_force_sensitivities_warn_of_pressed_skins(tmp_path):
    """PP-004: ``section_force_sensitivity.csv`` moves the same mesh, so it gives the same warning."""
    from types import SimpleNamespace

    from anisotropic_section_model.ply_failure import material_strength
    from anisotropic_section_model.solid import SolidSectionAnalysis
    from anisotropic_section_model.thin_walled import LayupParameter
    from onedfem.interfaces.blade.solid_sections import section_mesh
    from onedfem.post_processing.failure import write_section_force_sensitivity
    from onedfem.pre_processing.parsing.layup_sensitivity_parser import Response, format_layup_sensitivity_file
    from onedfem.pre_processing.parsing.section_forces_parser import format_section_forces_file

    geo = geometry([Station(z, 1.0, AF, pitch_axis=0.3) for z in (0.0, 2.0)])
    library = {1: lam(GLASS, [45], 0.003), 2: lam(GLASS, [-45], 0.002), 3: lam(CARBON, [0], 0.008)}
    mesh = section_mesh(geo.section_at(1.0), region_laminates({"skin": 1, "web": 2, "cap": 3}), section_solid_mesh,
                        library=library, element_size=0.04, section_id=1)
    (tmp_path / "layup_sensitivity.txt").write_text(format_layup_sensitivity_file(
        [LayupParameter(1, 0, "thickness"), LayupParameter(3, 0, "thickness")], [Response("compliance")]), encoding="utf-8")
    (tmp_path / "section_forces.txt").write_text(format_section_forces_file(
        [("a", 0, 0.5, "engine", np.array([0.0, 1e3, 0.0, 0.0, 1e3, 0.0]))]), encoding="utf-8")
    strength = material_strength(Xt=1e9, Xc=6e8, Yt=4e7, Yc=1.4e8, S12=7e7)
    with pytest.warns(UserWarning, match=r"^L1\.p1\.thickness: .*PP-004"):
        path = write_section_force_sensitivity(str(tmp_path), str(tmp_path / "out"), [SimpleNamespace(element_id=0)], None,
                                               [SolidSectionAnalysis(mesh)], {k: strength for k in mesh.materials})
    assert path is not None and os.path.exists(path)


def _kernel_rates_hold_the_squeeze() -> bool:
    """PP-004: a kernel before its BG-274 fix (its PR 754) keeps the pressed skins' depth scale fixed.
    The fix adds the record ``node_wedge_scale`` to the section solid mesh."""
    import dataclasses

    from implicit_geometry_kernel.mesh import SectionSolidMesh

    return "node_wedge_scale" not in {f.name for f in dataclasses.fields(SectionSolidMesh)}


@pytest.mark.slow
@pytest.mark.xfail(_kernel_rates_hold_the_squeeze(), strict=True, raises=AssertionError,
                   reason="PP-004: the kernel's thickness velocities hold the skins' squeeze at the trailing edge")
def test_kernel_mesh_skin_thickness_matches_a_re_built_section():
    """GJ's derivative to the skin thickness of a kernel-meshed NACA 0012 section with 9 mm skins,
    against the section built again with the skin thicker and thinner."""
    from anisotropic_section_model.solid import SolidSectionAnalysis, solid_section_derivative
    from anisotropic_section_model.thin_walled import LayupParameter
    from onedfem.interfaces.blade.solid_sections import section_mesh

    naca = Airfoil.naca4("0012")

    def analysis(skin):
        geo = BladeGeometry([Station(z, 1.0, naca, pitch_axis=0.3) for z in (0.0, 2.0)], "2D-F-LC-0R", skin, 0.008, 0.002,
                            web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="pinch")
        library = {1: lam(GLASS, [45], skin), 2: lam(GLASS, [-45], 0.002), 3: lam(CARBON, [0], 0.008)}
        return SolidSectionAnalysis(section_mesh(geo.section_at(1.0), region_laminates({"skin": 1, "web": 2, "cap": 3}),
                                                 section_solid_mesh, library=library, element_size=0.02))

    h = 1e-5
    exact = (analysis(0.009 + h).stiffness[5, 5] - analysis(0.009 - h).stiffness[5, 5]) / (2.0 * h)
    derivative = solid_section_derivative(analysis(0.009), LayupParameter(1, 0, "thickness")).stiffness[5, 5]
    assert derivative == pytest.approx(exact, rel=1e-2)


@pytest.mark.slow
def test_tapered_two_d_blade_takes_layup_sensitivities(tmp_path):
    """A tapered blade meshed in 2D (``kind="2d"``): its thin-walled taper is split by wall
    stack, and ``[Section_Taper_Ply_Rate]`` (section contract 3.2) gives the coupling's rate
    per ply of the mesh. Static compliance and tip deflection for a ply angle and a ply
    thickness of the skin (in the skin-only and the skin-and-cap stacks) match central differences of whole jobs re-built with the ply
    changed (re-tapered, and for a thickness the mesh moved at its own velocities: the kernel's
    mesh takes a wall's thickness from the geometry, which the changed laminate leaves alone)."""
    from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d
    from anisotropic_section_model.solid.mesh import SectionMesh
    from onedfem.pre_processing.parsing.layup_sensitivity_parser import Response, format_layup_sensitivity_file
    from onedfem.pre_processing.parsing.section_taper_parser import parse_section_taper_file
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

    def library(change=None):
        out = {1: LAMS["skin"], 2: LAMS["web"], 3: LAMS["cap"]}
        if change is not None:
            prm, h = change
            plies = list(out[prm.laminate_id].plies)
            p = plies[prm.ply]
            plies[prm.ply] = (ply(p.material, p.angle + h, p.thickness) if prm.kind == "angle"
                              else ply(p.material, p.angle, p.thickness + h))
            out[prm.laminate_id] = WallLaminate(plies)
        return out

    params = [LayupParameter(1, 1, "angle"), LayupParameter(1, 0, "thickness")]
    responses = [Response("compliance"), Response("displacement", 2, "UZ")]
    geo = geometry([Station(0.0, 1.2, AF, pitch_axis=0.3), Station(2.0, 0.8, AF, pitch_axis=0.3)])

    def moved(mesh, prm, h):
        return SectionMesh(mesh.nodes + h * mesh.velocities[(prm.laminate_id, prm.ply)], mesh.elements, mesh.kinds,
                           mesh.material_ids, mesh.theta, mesh.alpha, mesh.materials, section_id=mesh.section_id,
                           plies=mesh.plies, velocities=mesh.velocities, tie_points=mesh.tie_points)

    def run_job(tag, change=None, base=None):
        job = blade_beam_job(str(tmp_path / tag), geo, {"skin": 1, "web": 2, "cap": 3}, 2, kind="2d",
                             section_mesher=section_solid_mesh, library=library(change), pretwist=False, mesh_options={"element_size": 0.06},
                             loads={2.0: [0.0, 2e3, 5e3, 1e3, 0.0, 0.0]})
        if change is not None and change[0].kind == "thickness":
            write_section_mesh_2d(os.path.join(job.job_dir, "section_mesh_2d.txt"),
                                  {sid: moved(m, *change) for sid, m in base.sections.items()})
        with open(os.path.join(job.job_dir, "layup_sensitivity.txt"), "w", encoding="utf-8") as f:
            f.write(format_layup_sensitivity_file(params, responses))
        return job, _sensitivities(job.job_dir, tmp_path, tag)

    job, base = run_job("base")
    tapers = parse_section_taper_file(os.path.join(job.job_dir, "section_taper.txt"))
    assert all(t.ply_rates for t in tapers.values())
    for prm in params:
        h = 1e-2 if prm.kind == "angle" else 1e-7
        plus = run_job("plus", (prm, h), job)[1]
        minus = run_job("minus", (prm, -h), job)[1]
        for r in responses:
            key = (prm.label, r.label)
            fd = (float(plus[key]["response_value"]) - float(minus[key]["response_value"])) / (2 * h)
            assert float(base[key]["derivative"]) == pytest.approx(fd, rel=1e-4, abs=1e-9), key


def test_section_mesher_goes_with_two_d_sections(tmp_path):
    """``kind="2d"`` without the kernel's mesher warns; thin-walled sections refuse one."""
    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(2.0, 1.0, AF, pitch_axis=0.3)])
    with pytest.raises(ValueError, match="section_mesher meshes the sections of kind='2d'"):
        blade_beam_job(str(tmp_path / "tw"), geo, LAMS, 1, section_mesher=section_solid_mesh)
    with pytest.warns(DeprecationWarning, match="pass section_mesher="):
        job = blade_beam_job(str(tmp_path / "old"), geo, LAMS, 1, kind="2d", taper=False,
                             mesh_options={"element_size": 0.08, "velocities": False})
    assert os.path.exists(os.path.join(job.job_dir, "section_mesh_2d.txt"))


def test_gbt_blade_job_files(tmp_path):
    """GBT on a blade: the modes in ``element_section.txt``, the warping column, and every
    extra DOF held at the root with ``Q*`` (the example runs it; the cross-section modes of
    airfoil sections take minutes, too long here)."""
    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(2.0, 1.0, AF, pitch_axis=0.3)])
    job = blade_beam_job(str(tmp_path / "g"), geo, LAMS, 2, element_type="LinearGBTBeamElement3D", gbt_modes=3,
                         pretwist=False, taper=False)

    def read(name):
        with open(os.path.join(job.job_dir, name), encoding="utf-8") as f:
            return f.read().splitlines()

    sec = read("element_section.txt")
    assert sec[1].endswith("[modes]") and sec[2:] == ["0 1 3", "1 2 3"]
    el = read("element.txt")
    assert el[1].endswith("[warping]") and all(r.split()[3] == "LinearGBTBeamElement3D" for r in el[2:])
    held = [r.split()[2] for r in read("prescribed_displacement.txt")[2:]]
    assert held == ["UX", "UY", "UZ", "RX", "RY", "RZ", "Q*"]
    assert not os.path.exists(os.path.join(job.job_dir, "section_taper.txt"))
    assert not os.path.exists(os.path.join(job.job_dir, "precurvature.txt"))


def test_gbt_blade_job_of_sections_that_change_shape(tmp_path):
    """``taper="shape"``: every element names four neighbours on its own cut's walls, turned with
    the blade (no pretwist rate), and the tapering blade twists more than the same sections as
    prisms (``test_short_cantilever_modes`` checks a changing beam against a solid)."""
    from onedfem.pre_processing.parsing.section_geometry_parser import parse_section_geometry_file
    from onedfem.pre_processing.parsing.section_taper_parser import parse_section_taper_gbt

    geo = geometry([Station(0.0, 1.2, AF, twist=4.0, pitch_axis=0.3), Station(3.0, 0.6, AF, pitch_axis=0.3)])
    kw = dict(element_type="LinearGBTBeamElement3D", gbt_modes=2, loads={3.0: [0, 0, 0, 1e3, 0, 0]})
    job = blade_beam_job(str(tmp_path / "s"), geo, LAMS, 4, taper="shape", walls_around=16, **kw)
    files = {f: os.path.join(job.job_dir, f) for f in ("section_taper.txt", "section_geometry.txt", "precurvature.txt")}
    rows = parse_section_taper_gbt(files["section_taper.txt"])
    assert sorted(rows) == [0, 1, 2, 3] and not os.path.exists(files["precurvature.txt"])
    assert rows[1] == ((9, 10, 11, 12), pytest.approx(0.375))
    secs = parse_section_geometry_file(files["section_geometry.txt"])
    assert len(secs) == 4 + 4 * 4 and sorted(job.sections) == [1, 2, 3, 4]

    def walls(sid):
        return [(w.start, w.end) for w in secs[sid].walls]

    def chord(sid):
        return np.ptp([p[0] for p in secs[sid].points.values()])

    assert all(walls(k) == walls(2) for k in rows[1][0])
    chords = [chord(k) for k in (9, 10, 2, 11, 12)]                  # even steps along the taper
    assert np.all(np.diff(chords) < 0.0) and np.ptp(np.diff(chords)) < 0.05 * abs(chords[4] - chords[0])

    twist = run(job, tmp_path)[-1, 3]
    os.remove(files["section_taper.txt"])                            # the same sections as prisms
    assert twist > 1.01 * run(job, tmp_path)[-1, 3]


def _box_analysis(offset, angles=(0, 45, -45, -45, 45, 0)):
    """A 0.4 x 0.2 m box of 3 mm glass walls, their laminate ``offset`` off the walls' lines."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis

    corners = {1: (-0.2, -0.1), 2: (0.2, -0.1), 3: (0.2, 0.1), 4: (-0.2, 0.1)}
    skin = lam(GLASS, list(angles))
    return ThinWalledSectionAnalysis(MidlineGeometry(corners, [MidlineWall(i, i, i % 4 + 1, 1) for i in corners]),
                                     {1: WallLaminate(list(skin.plies), offset=offset)})


@pytest.mark.skipif(__import__("onedfem.pre_processing.off_line_walls", fromlist=["x"]).section_model_warns(),
                    reason="SC-001: the section model warns of these walls itself")
def test_gbt_modes_on_walls_off_their_lines_warn():
    """SC-001: GBT modes of walls whose laminates sit off their lines warn, by section and wall. A
    uniform wall warns from a tenth of its thickness off the line (equations: its bending about the
    line is ``D + A e^2 = 1.12 D`` there); walls on their lines and sections without GBT modes stay
    quiet."""
    import warnings

    from onedfem.pre_processing.off_line_walls import warn_off_line_gbt

    with pytest.warns(UserWarning, match=r"^section 7: walls 1, 2, 3, 4 have laminates off .*SC-001"):
        warn_off_line_gbt(_box_analysis(1.5e-3), 7, 2)
    with pytest.warns(UserWarning, match="SC-001"):
        warn_off_line_gbt(_box_analysis(0.11 * 3e-3, [0] * 6), 7, 2)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warn_off_line_gbt(_box_analysis(0.09 * 3e-3, [0] * 6), 7, 2)
        warn_off_line_gbt(_box_analysis(0.0), 7, 2)
        warn_off_line_gbt(_box_analysis(1.5e-3), 7, 0)


@pytest.mark.skipif(__import__("onedfem.pre_processing.off_line_walls", fromlist=["x"]).section_model_warns(),
                    reason="SC-001: the section model warns of these walls itself")
def test_gbt_blade_job_with_caps_on_the_skin_warns(tmp_path):
    """SC-001: a blade job by wall labels stacks its caps on the skin, off their lines; with GBT modes
    the job warns once it builds its sections, without them it does not."""
    import warnings

    from onedfem.workflow_orchestrator.job_model import load_job

    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(1.0, 1.0, AF, pitch_axis=0.3)])
    job = blade_beam_job(str(tmp_path / "g"), geo, LAMS, 1, taper=False, element_type="LinearGBTBeamElement3D",
                         gbt_modes=2, loads={1.0: [0, 0, 0, 1e3, 0, 0]})
    with pytest.warns(UserWarning, match="SC-001"):
        load_job(job.job_dir, str(tmp_path / "w"))
    job = blade_beam_job(str(tmp_path / "t"), geo, LAMS, 1, taper=False, element_type="LinearTimoshenkoBeamElement3D",
                         loads={1.0: [0, 0, 0, 1e3, 0, 0]})
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        load_job(job.job_dir, str(tmp_path / "w"))


@pytest.mark.parametrize("kw", [{"gbt_modes": 0}, {"kind": "2d"}, {"walls_around": 20, "taper": False}, {"taper": "x"},
                                {"element_type": "LinearTimoshenkoBeamElement3D", "gbt_modes": 0}])
def test_shape_taper_refusals(tmp_path, kw):
    geo = geometry([Station(0.0, 1.0, AF), Station(1.0, 1.0, AF)])
    base = dict(element_type="LinearGBTBeamElement3D", gbt_modes=2, taper="shape")
    with pytest.raises(ValueError, match="shape"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 1, **{**base, **kw})


def test_layered_job_keeps_the_trailing_edge_bond(tmp_path):
    """On a medial trailing edge a job from layer extents has the section of the job from wall labels."""
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis
    from implicit_geometry_kernel.structure import LayerExtent
    from laminate_constitutive_model.laminate_mechanics import Laminate

    t = {"skin": 0.009, "cap": 0.008, "web": 0.002}
    book = {"skin": (GLASS, 45.0), "cap": (CARBON, 0.0), "web": (GLASS, -45.0)}
    geo = BladeGeometry([Station(z, 1.0, Airfoil.naca4("0012"), pitch_axis=0.3) for z in (0.0, 2.0)], "2D-F-LC-0R", t["skin"],
                        t["cap"], t["web"], web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="medial")
    label = blade_beam_job(str(tmp_path / "label"), geo, region_laminates({k: WallLaminate([ply(*book[k], t[k])]) for k in book}),
                           1, taper=False)
    graph = geo.section_at(1.0).shell_graph()
    loop = [r.name for r in graph.loop]
    ext = [LayerExtent(f"skin@{r}", r, (0.0, 1.0), t["skin"], layer="skin", position=1) for r in loop]
    ext += [LayerExtent(f"cap@{r}", r, (0.0, 1.0), t["cap"], layer="cap", position=0) for r in loop if "spar_cap" in r]
    ext += [LayerExtent(f"web@{r.name}", r.name, (0.0, 1.0), t["web"], layer="web") for r in graph.webs]
    layered = blade_beam_job(str(tmp_path / "layered"), geo, {}, 1, taper=False, layers_for=_jet_layers(geo, ext),
                             laminate_for=lambda keys, ts, z: Laminate([ply(*book[_kind(k)], x) for k, x in zip(keys, ts)]))
    K = [np.asarray(ThinWalledSectionAnalysis(j.sections[1].section, j.sections[1].laminates).stiffness) for j in (label, layered)]
    np.testing.assert_allclose(np.diag(K[1]), np.diag(K[0]), rtol=1e-6)


def test_a_nose_down_blade_is_the_same_job(tmp_path):
    """Equations check (bug JI-007). The same blade lofted nose up with twist +t and nose down with
    twist -t has the same cuts, so it must give the same job: the same nose-up twist, pretwist
    rates and tip results (1e-12). Before the fix the nose-down job took its rates of the other
    sign, and its tip twist was 5 % off on this wing."""
    jobs = {}
    for sense, sign in (("nose_up", 1.0), ("nose_down", -1.0)):
        st = [Station(0.0, 1.2, AF, twist=sign * 6.0, pitch_axis=0.3), Station(4.0, 0.8, AF, twist=0.0, pitch_axis=0.3)]
        geo = BladeGeometry(st, "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3,
                            trailing_edge="pinch", twist_sense=sense)
        jobs[sense] = blade_beam_job(str(tmp_path / sense), geo, LAMS, 4, taper=False,
                                     loads={4.0: [0.0, 2e3, 5e3, 1e3, 0.0, 0.0]})
    up, down = jobs["nose_up"], jobs["nose_down"]
    np.testing.assert_allclose(down.twist, up.twist, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(down.pretwist, up.pretwist, rtol=0.0, atol=1e-15)
    assert up.pretwist[0] > 0.0                                      # nose-up twist falling outboard
    tips = [run(j, tmp_path)[-1] for j in (up, down)]
    np.testing.assert_allclose(tips[1], tips[0], rtol=1e-12, atol=1e-12 * np.abs(tips[0]).max())


def test_junctions_reach_every_section(tmp_path):
    """``junctions="faces"`` writes the option for every section, and a job without it writes none."""
    from onedfem.pre_processing.parsing.section_geometry_parser import parse_section_junctions

    geo = geometry([Station(0.0, 1.0, AF), Station(2.0, 1.0, AF)])
    tip = {}
    for junctions in ("points", "faces"):
        job = blade_beam_job(str(tmp_path / junctions), geo, LAMS, 2, junctions=junctions, taper=False,
                             loads={2.0: [0, 0, 1e3, 0, 0, 0]})
        written = parse_section_junctions(os.path.join(job.job_dir, "section_geometry.txt"))
        assert written == ({1: "faces", 2: "faces"} if junctions == "faces" else {})
        tip[junctions] = run(job, tmp_path)[-1, 2]
    assert 1.0 < tip["faces"] / tip["points"] < 1.1  # less material: a little softer
    with pytest.raises(ValueError, match="junctions must be"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 2, junctions="edges")
    with pytest.raises(ValueError, match="thin-walled"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 2, kind="2d", junctions="faces")


def test_rejects_types_without_frames(tmp_path):
    geo = geometry([Station(0.0, 1.0, AF), Station(1.0, 1.0, AF)])
    with pytest.raises(ValueError, match="element_type"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 1, element_type="NonlinearTimoshenkoBeamElement3D")
    with pytest.raises(ValueError, match="gbt_modes needs"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 1, gbt_modes=2)
    with pytest.raises(ValueError, match="no node"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 2, loads={0.3: [0, 0, 1.0, 0, 0, 0]})


@pytest.mark.slow
def test_corotational_prebent_blade(tmp_path):
    """A prebent, swept and twisted blade with corotational Timoshenko elements through the
    nonlinear runner: at a small load it is the linear blade; under a large flap load the
    tip runs in towards the root, as it must on a bent cantilever."""
    st = [Station(0.0, 1.0, AF, pitch_axis=0.3), Station(2.0, 1.0, AF, twist=6.0, pitch_axis=0.3, offset=(0.02, 0.05)),
          Station(4.0, 1.0, AF, twist=12.0, pitch_axis=0.3, offset=(0.06, 0.20))]
    geo = geometry(st)
    small = {4.0: blade_to_job([0, 10.0, 0, 0, 0, 0])}
    lin = run(blade_beam_job(str(tmp_path / "lin"), geo, LAMS, 4, loads=small), tmp_path)
    cr = run(blade_beam_job(str(tmp_path / "cr"), geo, LAMS, 4, loads=small,
                            element_type="CorotationalTimoshenkoBeamElement3D"), tmp_path)
    # the linear pretwisted element is condensed from 8 straight sub-elements, so it is the more refined
    # of the two: 4 corotational elements are 1.3 % stiffer in flap
    np.testing.assert_allclose(cr[:, :6], lin[:, :6], rtol=0, atol=2e-2 * np.abs(lin[:, :6]).max())
    big_load = blade_to_job([0, 1.0, 0, 0, 0, 0]) * 10.0 * (0.4 / abs(lin[-1, 2]))   # linear tip: 10 % of span
    big = run(blade_beam_job(str(tmp_path / "big"), geo, LAMS, 4, loads={4.0: big_load},
                             element_type="CorotationalTimoshenkoBeamElement3D"), tmp_path)
    assert 0.25 < big[-1, 2] < 0.4            # the flap deflection, a little below the linear 0.4
    assert big[-1, 0] < -1e-3                 # the tip runs in along the span


def test_breaks_put_a_node_at_every_ply_drop(tmp_path):
    from onedfem.interfaces.blade.blade_beam_job import _with_breaks

    z = np.linspace(0.0, 4.0, 9)  # 0.5 m elements
    # 1.02 snaps the 1.0 node, 1.25 is a new node, 4.0 and 5.0 are at or past the tip
    out = _with_breaks(z, [1.25, 1.02, 4.0, 5.0, 1.25])
    np.testing.assert_allclose(out, [0.0, 0.5, 1.02, 1.25, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0])
    # a break next to a node already moved onto a break is added, not snapped
    np.testing.assert_allclose(_with_breaks(z, [1.0, 1.04]), [0, 0.5, 1.0, 1.04, 1.5, 2, 2.5, 3, 3.5, 4])
    with pytest.raises(ValueError, match="finite"):
        _with_breaks(z, [np.nan])
    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(4.0, 1.0, AF, pitch_axis=0.3)])
    job = blade_beam_job(str(tmp_path / "job"), geo, LAMS, n_elements=4, breaks=(1.3, 2.95))
    np.testing.assert_allclose(job.nodes[:, 0], [0.0, 1.0, 1.3, 2.0, 2.95, 4.0])


def _kind(key):
    return "cap" if "cap" in key else "web" if "web" in key else "skin"


def _section_file(job):
    from onedfem.pre_processing.parsing.laminate_parser import parse_laminate_file
    from onedfem.pre_processing.parsing.section_geometry_parser import parse_section_geometry_file

    lams = parse_laminate_file(os.path.join(job.job_dir, "laminate.txt"))
    return parse_section_geometry_file(os.path.join(job.job_dir, "section_geometry.txt"), lams.keys()), lams


def _jet_layers(geo, extents):
    """``layers_for(cut)`` from the kernel's section jet at the cut's arc length (same builder cut)."""
    from implicit_geometry_kernel.blade import BladeField, probe, reference_axis

    field, axis = BladeField(geo, refine=False), reference_axis(geo)
    return lambda cut: probe(field, float(axis.arc_length([float(cut.z)])[0])).layer_assignment(extents)


def test_layered_cuts_without_extents_keep_the_wall_laminates(tmp_path):
    """With no layer extents every segment keeps its wall label, so ``laminate_for`` by label gives the same job."""
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

    st = [Station(0.0, 1.2, AF, twist=6.0, pitch_axis=0.3), Station(4.0, 0.8, AF, twist=0.0, pitch_axis=0.3)]
    geo = geometry(st)
    calls = []

    def laminate_for(keys, thicknesses, z):
        # a capped skin keeps both labels, cap inside: stack them as the wall laminates are merged
        calls.append(keys)
        return WallLaminate([p for k in keys for p in LAMS[_kind(k)].lcm_plies])

    no_extents = _jet_layers(geo, [])

    base = blade_beam_job(str(tmp_path / "base"), geo, LAMS, 3, taper=False)
    layered = blade_beam_job(str(tmp_path / "layered"), geo, {}, 3, taper=False, laminate_for=laminate_for, layers_for=no_extents)
    assert ("spar_cap_suction_surface", "skin_suction_surface:bay_0") in calls
    (s0, l0), (s1, l1) = _section_file(base), _section_file(layered)
    assert sorted(s0) == sorted(s1) == [1, 2, 3]
    for sid in s0:
        K0 = ThinWalledSectionAnalysis(s0[sid], l0).classical_stiffness
        K1 = ThinWalledSectionAnalysis(s1[sid], l1).classical_stiffness
        np.testing.assert_allclose(K1, K0, rtol=1e-9, atol=1e-9 * np.abs(K0).max())
    with open(os.path.join(base.job_dir, "precurvature.txt"), encoding="utf-8") as f0, \
            open(os.path.join(layered.job_dir, "precurvature.txt"), encoding="utf-8") as f1:
        assert f0.read() == f1.read()


def test_layered_cuts_take_the_plies_of_each_segment(tmp_path):
    """Extents give each segment its own stack: the job's sections are the section model's layered cuts."""
    from implicit_geometry_kernel.structure import LayerExtent
    from laminate_constitutive_model.laminate_mechanics import Laminate
    from anisotropic_section_model import ThinWalledSection
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(4.0, 1.0, AF, pitch_axis=0.3)])
    graph = geo.section_at(1.0).shell_graph()
    loop = [r.name for r in graph.loop]
    webs = [r.name for r in graph.webs]
    ext = [LayerExtent(f"skin@{h}", h, (0.0, 1.0), 0.002, layer="skin", position=0) for h in loop]
    ext += [LayerExtent(f"cap@{h}", h, (0.0, 1.0), 0.006, layer="cap", position=1) for h in loop if "spar_cap" in h]
    ext += [LayerExtent(f"web@{h}", h, (0.0, 1.0), 0.002, layer="web", z_range=(0.0, 2.0)) for h in webs]
    book = {"skin": (GLASS, 45.0), "cap": (CARBON, 0.0), "web": (GLASS, -45.0)}

    def laminate_for(keys, thicknesses, z):
        return Laminate([ply(book[_kind(k)][0], book[_kind(k)][1], t) for k, t in zip(keys, thicknesses)])

    layers_for = _jet_layers(geo, ext)
    job = blade_beam_job(str(tmp_path / "job"), geo, {}, 4, taper=False, laminate_for=laminate_for,
                         layers_for=layers_for)
    secs, lams = _section_file(job)
    for e, z in enumerate((0.5, 3.5)):
        cut = geo.section_at(z)
        np.testing.assert_allclose(cut.offset, 0.0, atol=1e-15)   # the job measures from the pitch axis
        direct = ThinWalledSection.from_layered_cut(cut, layers_for(cut), laminate_for,
                                                    wall_bending="deformable")
        K = ThinWalledSectionAnalysis(secs[1 + 3 * e], lams).classical_stiffness
        np.testing.assert_allclose(K, direct.analysis.classical_stiffness, rtol=1e-9,
                                   atol=1e-9 * np.abs(K).max())


def _capped_blade(tmp_path, name, change=None, layered=True):
    """A one-element blade job of skin, cap and web plies, one of them ``(layer, h)`` thicker:
    layer extents on one geometry (``layered``), or a loft built again with the wall thicker."""
    from implicit_geometry_kernel.structure import LayerExtent
    from laminate_constitutive_model.laminate_mechanics import Laminate

    st = [Station(0.0, 1.0, AF, pitch_axis=0.3), Station(2.0, 1.0, AF, pitch_axis=0.3)]
    t = {"skin": 0.003, "cap": 0.008, "web": 0.002}
    if change:
        t[change[0]] += change[1]
    book = {"skin": (GLASS, 45.0), "cap": (CARBON, 0.0), "web": (GLASS, -45.0)}
    kw = {"taper": False, "loads": {2.0: [0.0, 2e3, 5e3, 1e3, 0.0, 0.0]}}
    d = str(tmp_path / name)
    if not layered:
        geo = BladeGeometry(st, "2D-F-LC-0R", t["skin"], t["cap"], t["web"], web_positions=(0.18, 0.48), pitch_axis=0.3,
                            trailing_edge="pinch")
        return blade_beam_job(d, geo, region_laminates({k: WallLaminate([ply(*book[k], t[k])]) for k in book}), 1, **kw)
    geo = geometry(st)
    graph = geo.section_at(1.0).shell_graph()
    loop = [r.name for r in graph.loop]
    ext = [LayerExtent(f"skin@{r}", r, (0.0, 1.0), t["skin"], layer="skin", position=1) for r in loop]
    ext += [LayerExtent(f"cap@{r}", r, (0.0, 1.0), t["cap"], layer="cap", position=0) for r in loop if "spar_cap" in r]
    ext += [LayerExtent(f"web@{r.name}", r.name, (0.0, 1.0), t["web"], layer="web") for r in graph.webs]
    return blade_beam_job(d, geo, {}, 1, layers_for=_jet_layers(geo, ext), **kw, laminate_for=lambda keys, ts, z: Laminate(
        [ply(*book[_kind(k)], x) for k, x in zip(keys, ts)]))


@pytest.mark.parametrize("layered", [True, False], ids=["layers", "labels"])
def test_blade_jobs_name_the_surface_each_laminate_keeps(layered, tmp_path):
    """Skins and caps keep the outer mould line (``top``); the web's laminate is not listed."""
    from onedfem.pre_processing import parse_laminate_fixed_surfaces

    job = _capped_blade(tmp_path, "job", layered=layered)
    held = parse_laminate_fixed_surfaces(os.path.join(job.job_dir, "laminate.txt"))
    _, lams = _section_file(job)
    web = [lid for lid, lam_ in lams.items() if lam_.lcm_plies[0].angle == -45.0]
    assert len(web) == 1 and held == {lid: "top" for lid in lams if lid not in web}


@pytest.mark.slow
@pytest.mark.parametrize("layered", [True, False], ids=["layers", "labels"])
def test_blade_thickness_sensitivities_match_re_built_blades(layered, tmp_path):
    """Thickness derivatives of a blade job against jobs of the blade built again with the thicker
    layer, summed over the laminates that hold it. On layer extents every layer agrees; when the
    loft itself is built again, so do caps and webs, while a skin also moves the walls' mid-lines
    (the webs shorten), which the derivative holds."""
    from onedfem.pre_processing.parsing.layup_sensitivity_parser import Response, format_layup_sensitivity_file
    from anisotropic_section_model.thin_walled import LayupParameter

    base = _capped_blade(tmp_path, "base", layered=layered)
    _, lams = _section_file(base)
    angle = {"skin": 45.0, "cap": 0.0, "web": -45.0}
    where = {k: [(lid, i) for lid, lam_ in lams.items() for i, p in enumerate(lam_.lcm_plies) if p.angle == a]
             for k, a in angle.items()}
    responses = [Response("compliance"), Response("displacement", 1, "UZ"), Response("displacement", 1, "RX")]

    def solve(job, params):
        with open(os.path.join(job.job_dir, "layup_sensitivity.txt"), "w", encoding="utf-8") as f:
            f.write(format_layup_sensitivity_file([LayupParameter(*p, "thickness") for p in params], responses))
        return _sensitivities(job.job_dir, tmp_path, os.path.basename(job.job_dir)).values()

    rows = list(solve(base, [p for ps in where.values() for p in ps]))
    h = 1e-6
    for layer, held in where.items():
        values = [{r["response"]: float(r["response_value"]) for r in solve(
            _capped_blade(tmp_path, f"{layer}{s}", (layer, s * h), layered), held[:1])} for s in (1, -1)]
        for r in responses:
            fd = (values[0][r.label] - values[1][r.label]) / (2 * h)
            exact = sum(float(q["derivative"]) for q in rows
                        if q["response"] == r.label and (int(q["laminate_id"]), int(q["ply"]) - 1) in held)
            if layered or layer != "skin":
                assert exact == pytest.approx(fd, rel=1e-4), (layer, r.label)
            elif r.label != "RX@1":
                assert exact == pytest.approx(fd, rel=0.06), (layer, r.label)


def test_layered_cuts_refusals(tmp_path):
    geo = geometry([Station(0.0, 1.0, AF), Station(1.0, 1.0, AF)])

    def lf(keys, thicknesses, z):
        return LAMS[_kind(keys[0])]

    with pytest.raises(ValueError, match="go together"):
        blade_beam_job(str(tmp_path / "x"), geo, {}, 1, taper=False, laminate_for=lf)
    with pytest.raises(ValueError, match="go together"):
        blade_beam_job(str(tmp_path / "x"), geo, {}, 1, taper=False, layers_for=lf)
    with pytest.raises(ValueError, match="kind='thin_walled'"):
        blade_beam_job(str(tmp_path / "x"), geo, {}, 1, kind="2d", taper=False, laminate_for=lf, layers_for=lf)


TAPERED = [Station(0.0, 1.2, AF, twist=6.0, pitch_axis=0.3), Station(4.0, 0.8, AF, twist=0.0, pitch_axis=0.3)]


def _stacked(keys, thicknesses, z):
    """``laminate_for`` that stacks each key's wall laminate, as a label job merges a cap on a skin."""
    return WallLaminate([p for k in keys for p in LAMS[_kind(k)].lcm_plies])


def _book_extents(geo, cap=(0.0, 1.0)):
    """Layer extents of skin, cap and web plies; the cap covers ``cap`` of each spar-cap run, so
    other segments of the same wall label get other stacks."""
    from implicit_geometry_kernel.structure import LayerExtent

    graph = geo.section_at(1.0).shell_graph()
    loop = [r.name for r in graph.loop]
    ext = [LayerExtent(f"skin@{r}", r, (0.0, 1.0), 0.003, layer="skin", position=1) for r in loop]
    ext += [LayerExtent(f"cap@{r}", r, cap, 0.008, layer="cap", position=0) for r in loop if "spar_cap" in r]
    ext += [LayerExtent(f"web@{r.name}", r.name, (0.0, 1.0), 0.002, layer="web") for r in graph.webs]
    return ext


def _book(angles):
    from laminate_constitutive_model.laminate_mechanics import Laminate

    mats = {"skin": GLASS, "cap": CARBON, "web": GLASS}
    return lambda keys, ts, z: Laminate([ply(mats[_kind(k)], angles[_kind(k)], x) for k, x in zip(keys, ts)])


ANGLES = {"skin": 45.0, "cap": 0.0, "web": -45.0}


@pytest.mark.parametrize("jets", [False, True], ids=["cuts", "jets"])
def test_layered_taper_without_extents_is_the_label_taper(jets, tmp_path):
    """Equations check. With no layer extents every segment keeps its wall label, so the taper of
    the layered job (``_layered_taper``) must be the label job's (the section model's
    ``section_taper_from_geometry``) on the same tapered, twisted loft, cut by the builder or
    read from section jets (their span rates). Tolerance 1e-12 of the largest entry: the walls,
    stacks and cuts are the same and only their numbering differs, so only round-off may differ."""
    import functools

    geo = geometry(TAPERED)
    kw = {}
    if jets:
        from implicit_geometry_kernel.blade import BladeField, probe, reference_axis

        kw = {"probe": functools.partial(probe, BladeField(geo, refine=False)), "axis": reference_axis(geo)}
    base = blade_beam_job(str(tmp_path / "base"), geo, LAMS, 3, **kw)
    layered = blade_beam_job(str(tmp_path / "layered"), geo, {}, 3, laminate_for=_stacked,
                             layers_for=_jet_layers(geo, []), **kw)
    assert sorted(layered.tapers) == [0, 1, 2]
    for e, t in base.tapers.items():
        row = t.as_row()
        assert np.abs(row).max() > 0.0
        np.testing.assert_allclose(layered.tapers[e].as_row(), row, rtol=0.0, atol=1e-12 * np.abs(row).max())


def _split_ok(job):
    """``C, Q = sum_l A_l parts[l]`` over laminates ``l`` of ``laminate.txt`` (U6, ``section_taper.txt``)."""
    from anisotropic_section_model.thin_walled import beam_wall_stiffness
    from onedfem.pre_processing.parsing.section_taper_parser import parse_section_taper_file

    _, lams = _section_file(job)
    read = parse_section_taper_file(os.path.join(job.job_dir, "section_taper.txt"))
    assert sorted(read) == sorted(job.tapers)
    for e, t in read.items():
        np.testing.assert_array_equal(t.as_row(), job.tapers[e].as_row())
        assert set(t.parts) <= set(lams), (e, sorted(t.parts), sorted(lams))
        total = sum(float(beam_wall_stiffness(lams[lid]).matrix[0, 0]) * np.asarray(row) for lid, row in t.parts.items())
        np.testing.assert_allclose(total, t.as_row(), rtol=0.0, atol=1e-12 * np.abs(t.as_row()).max())


def test_layered_taper_split_names_the_job_laminates(tmp_path):
    """Equations check. A layered job whose caps cover part of each cap run (so a wall label has
    several stacks) writes ``[Section_Taper_Laminate]`` rows that rebuild its ``[Section_Taper]``
    rows exactly, ``C, Q = sum_l A_l parts[l]``, and every ``l`` is a laminate of ``laminate.txt``,
    with ``A_l`` its axial wall stiffness. Tolerance 1e-12 of the largest entry: a sum of the same
    terms in another order."""
    geo = geometry(TAPERED)
    job = blade_beam_job(str(tmp_path / "job"), geo, {}, 3, laminate_for=_book(ANGLES),
                         layers_for=_jet_layers(geo, _book_extents(geo, cap=(0.2, 0.8))))
    _split_ok(job)


def test_label_taper_split_names_the_job_laminates(tmp_path):
    """The same check on a label job (``section_taper_from_geometry``), which numbers the split by
    the cut's wall stacks (eight on this loft) while ``laminate.txt`` merges equal stacks (three)."""
    _split_ok(blade_beam_job(str(tmp_path / "job"), geometry(TAPERED), LAMS, 2))


def _tapered_layered(tmp_path, name, d_skin=0.0):
    """A two-element tapered layered blade job under tip loads, its skin plies turned by ``d_skin`` degrees."""
    geo = geometry(TAPERED)
    angles = dict(ANGLES, skin=ANGLES["skin"] + d_skin)
    return blade_beam_job(str(tmp_path / name), geo, {}, 2, laminate_for=_book(angles), pretwist=False,
                          layers_for=_jet_layers(geo, _book_extents(geo, cap=(0.2, 0.8))),
                          loads={4.0: [0.0, 2e3, 5e3, 1e3, 0.0, 0.0]})


@pytest.mark.slow
def test_layered_taper_angle_sensitivities_match_re_built_blades(tmp_path):
    """Numerics check. The skin-ply angle derivative of the tip deflections and twist of a tapered
    layered job (the taper's share through ``[Section_Taper_Laminate]``) against central
    differences of jobs built again with the skin plies turned by -+1e-2 degree. (A cap ply at
    0 degrees would not do: the walls' axial stiffness is stationary there, so the taper's share
    of its derivative is zero whichever laminates the split names.) Tolerance 1e-5 relative, which
    still catches a taper share that names the wrong laminates (it moved the derivatives by
    percent). The step sits between two errors, both measured on this job. Truncation, of order
    h^2: below 1e-7 at h = 1e-2 (3e-6 to 8e-6 at h = 1e-1). Noise: the section model's shear
    stiffnesses of these sections carry round-off of up to about 5e-9 of their size, which a
    difference over 2h magnifies as 1/h: up to 1.1e-5 at h = 1e-3, so that step failed on some
    machines and passed on others, and about 1e-6 at h = 1e-2."""
    from onedfem.pre_processing.parsing.layup_sensitivity_parser import Response, format_layup_sensitivity_file
    from anisotropic_section_model.thin_walled import LayupParameter

    base = _tapered_layered(tmp_path, "base")
    assert base.tapers
    _, lams = _section_file(base)
    # the skin plies are the only ones at +45 degrees (caps 0, webs -45)
    skin = [(lid, i) for lid, lam_ in lams.items() for i, p in enumerate(lam_.lcm_plies) if p.angle == ANGLES["skin"]]
    assert skin
    responses = [Response("displacement", 2, "UY"), Response("displacement", 2, "UZ"), Response("displacement", 2, "RX")]
    with open(os.path.join(base.job_dir, "layup_sensitivity.txt"), "w", encoding="utf-8") as f:
        f.write(format_layup_sensitivity_file([LayupParameter(lid, i, "angle") for lid, i in skin], responses))
    rows = _sensitivities(base.job_dir, tmp_path, "base").values()
    h = 1e-2
    U = [run(_tapered_layered(tmp_path, f"skin{s}", s * h), tmp_path)[2] for s in (1, -1)]
    for r, comp in zip(responses, (1, 2, 3)):
        fd = (U[0][comp] - U[1][comp]) / (2 * h)
        exact = sum(float(q["derivative"]) for q in rows if q["response"] == r.label)
        assert exact == pytest.approx(fd, rel=1e-5), r.label


def _tapered_label(tmp_path, name, d_skin=0.0):
    """A two-element tapered label blade job under tip loads, its +45 degree skin plies turned by ``d_skin`` degrees."""
    skin = [a + d_skin if a == 45 else a for a in (0, 45, -45, -45, 45, 0)]
    return blade_beam_job(str(tmp_path / name), geometry(TAPERED), dict(LAMS, skin=lam(GLASS, skin)), 2, pretwist=False,
                          loads={4.0: [0.0, 2e3, 5e3, 1e3, 0.0, 0.0]})


@pytest.mark.slow
def test_label_taper_angle_sensitivities_match_re_built_blades(tmp_path):
    """Numerics check (JI-005). The +45 degree skin-ply angle derivative of the tip deflections and
    twist of a tapered label job against central differences of jobs built again with those plies
    turned by -+1e-2 degree, as ``test_layered_taper_angle_sensitivities_match_re_built_blades``
    does for layered jobs, with the same tolerance and step and for the same reasons. Before the
    fix the taper's share named the cut's wall stacks and UZ was 4.5 % off."""
    from onedfem.pre_processing.parsing.layup_sensitivity_parser import Response, format_layup_sensitivity_file
    from anisotropic_section_model.thin_walled import LayupParameter

    base = _tapered_label(tmp_path, "base")
    assert base.tapers
    _, lams = _section_file(base)
    # +45 degree plies outside the webs (the only four-ply laminate) are the skin's: the caps are 0
    skin = [(lid, i) for lid, lam_ in lams.items() if len(lam_.lcm_plies) != 4
            for i, p in enumerate(lam_.lcm_plies) if p.angle == 45.0]
    assert skin
    responses = [Response("displacement", 2, "UY"), Response("displacement", 2, "UZ"), Response("displacement", 2, "RX")]
    with open(os.path.join(base.job_dir, "layup_sensitivity.txt"), "w", encoding="utf-8") as f:
        f.write(format_layup_sensitivity_file([LayupParameter(lid, i, "angle") for lid, i in skin], responses))
    rows = _sensitivities(base.job_dir, tmp_path, "base").values()
    h = 1e-2
    U = [run(_tapered_label(tmp_path, f"skin{s}", s * h), tmp_path)[2] for s in (1, -1)]
    for r, comp in zip(responses, (1, 2, 3)):
        fd = (U[0][comp] - U[1][comp]) / (2 * h)
        exact = sum(float(q["derivative"]) for q in rows if q["response"] == r.label)
        assert exact == pytest.approx(fd, rel=1e-5), r.label


def test_steep_taper_warns(tmp_path):
    """A job whose elements change chord faster than the checked range (``TAPER_CHORD_RATE``) warns
    when it writes their taper coupling, and not without it."""
    import warnings
    from onedfem.interfaces.blade.blade_beam_job import TAPER_CHORD_RATE

    st = [Station(0.0, 1.6, AF, pitch_axis=0.3), Station(1.0, 0.8, AF, pitch_axis=0.3)]
    assert 0.8 > TAPER_CHORD_RATE
    with pytest.warns(UserWarning, match="m per metre of span"):
        blade_beam_job(str(tmp_path / "steep"), geometry(st), LAMS, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        blade_beam_job(str(tmp_path / "prismatic"), geometry(st), LAMS, 1, taper=False)
        blade_beam_job(str(tmp_path / "gentle"), geometry(TAPERED), LAMS, 1)
