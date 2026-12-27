"""Temperature and moisture loads of beams on 2D sections (``thermal_load.txt``, R24, E4b).

A free beam expands without section forces, a held one carries ``-K psi_T``; the 3D stresses
hold the section's residual stresses. Classic elements take the provider's free strains as an
initial strain, mode-basis elements the basis' own load; both are checked against closed
forms, the section solver and each other.
"""

from __future__ import annotations

import csv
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

from onedfem.pre_processing.parsing.thermal_load_parser import parse_thermal_load_file  # noqa: E402

common = job.common
EB, BEN = "LinearEulerBernoulliBeamElement3D", "LinearBenscoterBeamElement3D"
NONLINEAR = ("[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-6\nrelative_tolerance = 1e-10\n"
       "relative_reference = first_residual\nmax_iterations = 40\ntolerance_delta_u = 1e-14\n\n[Solver]\n"
       "type = direct\ntolerance = 1e-12\n\n[Nonlinear]\nnum_increments = 6\nline_search = false\n")
CLASSIC = [EB, job.TIM, BEN]
N_EL, L = job.N_EL, job.L
ALPHA = 23e-6
ISO = {1: (ALPHA, ALPHA, ALPHA, 0.0, 0.0, 0.0)}
COMPOSITE = {1: (-0.5e-6, 27e-6, 27e-6, 0.0, 0.6, 0.6)}


def _composite_section():
    s = job._box_section()
    mat = {1: common.Material(135e9, 9e9, 5e9, 0.3, 5e9, 3.2e9, 1600.0)}
    # unlike walls: the free beam bends both ways and twists too
    lam = {1: [(1, 0.0, 1e-3), (1, 30.0, 1e-3)], 2: [(1, 90.0, 1e-3), (1, 30.0, 1e-3)]}
    walls = [(i, a, b, 2 if i > 2 else 1) for i, a, b, _ in s.walls]
    return common.SectionSpec(s.points, walls, mat, lam, n_sub=4)


def _mesh(spec):
    from anisotropic_section_model.solid.mesh import SectionMesh

    tw = common.build_analysis(spec)
    return SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=6)


@pytest.fixture(scope="module")
def box():
    return _mesh(job._box_section())


@pytest.fixture(scope="module")
def composite():
    return _mesh(_composite_section())


def _thermal(jd, expansions, load, elements=None):
    with open(os.path.join(jd, "thermal_load.txt"), "w", encoding="utf-8") as f:
        f.write("[Material_Expansion]\n[material_id] [alpha_1] [alpha_2] [alpha_3] [beta_1] [beta_2] [beta_3]\n")
        f.writelines(f"{m} " + " ".join(map(repr, v)) + "\n" for m, v in expansions.items())
        f.write("[Thermal_Load]\n[element_id] [dT] [dT_dy] [dT_dz] [dC] [dC_dy] [dC_dz]\n")
        f.writelines(f"{e} " + " ".join(f"{float(v)!r}" for v in load) + "\n" for e in (range(N_EL) if elements is None else elements))


def _solve(tmp_path, name, etype, mesh, expansions, load, basis=None, held=(), tip=None):
    """Nodal displacements and result directory; ``held`` are the DOFs held at the tip too."""
    from onedfem.workflow_orchestrator.run_job import process_job

    jd = str(tmp_path / "jobs" / name)
    rows = None if basis is None else job._rows(*basis)
    job._write(jd, etype, mesh, rows, supports=())
    if "Benscoter" in etype:                               # needs the [warping] DOF
        path = os.path.join(jd, "element.txt")
        with open(path, encoding="utf-8") as f:
            text = f.read()
        with open(path, "w", encoding="utf-8") as f:
            f.write(text.replace(" 2 0\n", " 2 1\n"))
    with open(os.path.join(jd, "prescribed_displacement.txt"), "a", encoding="utf-8") as f:
        f.writelines(f"{100 + i} {N_EL} {d} 0.0 displacement\n" for i, d in enumerate(held))
    with open(os.path.join(jd, "point_load.txt"), "w", encoding="utf-8") as f:
        f.write("[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
                f"{L} 0 0 " + " ".join(repr(float(v)) for v in (tip or [0.0] * 6)) + "\n")
    _thermal(jd, expansions, load)
    res = common.results_dir(str(tmp_path / "res" / name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(N_EL + 1, -1), str(tmp_path / "res" / name)


def _stresses(res):
    """``(N_EL, points, 6)`` section-axes stresses at the element mid-points."""
    cols = ["sigma_xx", "sigma_yy", "sigma_zz", "tau_yz", "tau_xz", "tau_xy"]
    path = os.path.join(res, "secondary_results", "section_stresses", "section_stresses.csv")
    with open(path, newline="", encoding="utf-8") as f:
        return np.array([[float(r[c]) for c in cols] for r in csv.DictReader(f)]).reshape(N_EL, -1, 6)


def _response(mesh, expansions, load):
    """The section solver's own free beam under ``load``, and its analysis."""
    import dataclasses

    from anisotropic_section_model.solid.material import HygrothermalProperties
    from anisotropic_section_model.solid.mesh import SectionMesh
    from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField

    mats = {k: dataclasses.replace(m, hygrothermal=HygrothermalProperties(*expansions[1]))
            for k, m in mesh.materials.items()}
    an = SolidSectionAnalysis(SectionMesh(mesh.nodes, mesh.elements, mesh.kinds, mesh.material_ids, mesh.theta,
                                          mesh.alpha, mats))
    return an, an.hygrothermal(LinearSectionField(load[0], tuple(load[1:3]), load[3], tuple(load[4:6])))


@pytest.mark.parametrize("etype, basis", [(t, None) for t in CLASSIC] + [(job.MB, ("beam", 0)), (job.MB, ("solid_gbt", 2))])
def test_a_free_isotropic_beam_expands_without_stress(tmp_path, box, etype, basis):
    """A field linear over the section is compatible: extension, constant curvature, no stress."""
    dT, gy, gz = 80.0, 200.0, -500.0
    U, res = _solve(tmp_path, "free", etype, box, ISO, [dT, gy, gz, 0, 0, 0], basis)
    # u = eps x; theta_y' = kappa = alpha dT_dz -> w = -kappa x^2 / 2, theta_z' = -alpha dT_dy -> v = -...
    tip = [ALPHA * dT * L, -ALPHA * gy * L**2 / 2, -ALPHA * gz * L**2 / 2, 0.0, ALPHA * gz * L, -ALPHA * gy * L]
    np.testing.assert_allclose(U[-1, :6], tip, rtol=1e-5, atol=1e-8)
    s = _stresses(res)
    inner = s if basis is None else s[N_EL // 2:]          # a mode-basis root holds the section's expansion
    assert np.abs(inner).max() < 1e-4 * 70e9 * ALPHA * dT


@pytest.mark.parametrize("etype, basis", [(t, None) for t in CLASSIC] + [(job.MB, ("beam", 0))])
def test_a_beam_held_at_both_ends(tmp_path, box, etype, basis):
    dT = 50.0
    _, res = _solve(tmp_path, "held", etype, box, ISO, [dT, 0, 0, 0, 0, 0], basis, held=common.STANDARD_DOFS)
    s = _stresses(res)[N_EL // 2]
    np.testing.assert_allclose(s[:, 0], -70e9 * ALPHA * dT, rtol=2e-3)
    assert np.abs(s[:, 1:]).max() < 5e-3 * 70e9 * ALPHA * dT


@pytest.mark.parametrize("etype", CLASSIC)
def test_a_composite_section_bends_twists_and_keeps_its_residual_stress(tmp_path, composite, etype):
    load = [-100.0, 0.0, 300.0, 0.004, 0.0, 0.0]
    an, resp = _response(composite, COMPOSITE, load)
    psi = resp.free_strains
    assert np.abs(psi[[1, 2, 5]]).min() > 1e-6             # the free beam bends and twists
    U, res = _solve(tmp_path, "c", etype, composite, COMPOSITE, load)
    np.testing.assert_allclose(U[-1, [0, 3, 4, 5]], L * psi[[0, 5, 1, 2]], rtol=1e-6)
    ref = np.array([p.stress for p in an.point_stresses(hygrothermal=resp)])
    assert np.abs(ref).max() > 1e7
    np.testing.assert_allclose(_stresses(res)[N_EL // 2], ref, atol=2e-5 * np.abs(ref).max())


@pytest.mark.parametrize("basis", [("beam", 0), ("solid_gbt", 2)])
def test_mode_basis_composite_free_beam(tmp_path, composite, basis):
    """The basis need not hold the free beam's warping: away from the ends the strains and the
    residual stresses are still the section solver's (within the slow end of the end layers)."""
    load = [-100.0, 0.0, 300.0, 0.004, 0.0, 0.0]
    an, resp = _response(composite, COMPOSITE, load)
    U, res = _solve(tmp_path, "mb", job.MB, composite, COMPOSITE, load, basis)
    ref = np.array([p.stress for p in an.point_stresses(hygrothermal=resp)])
    np.testing.assert_allclose(_stresses(res)[N_EL // 2], ref, atol=1.5e-2 * np.abs(ref).max())
    m = N_EL // 2
    rate = (U[m + 1, [0, 3, 4, 5]] - U[m - 1, [0, 3, 4, 5]]) * N_EL / (2 * L)
    psi = resp.free_strains[[0, 5, 1, 2]]
    np.testing.assert_allclose(rate, psi, atol=1.5e-2 * np.abs(psi).max())


def _csv(*path):
    with open(os.path.join(*path), encoding="utf-8") as f:
        rows = [ln for ln in f if not ln.startswith("#")]
    return list(csv.DictReader(rows))


def test_the_secondary_results_carry_the_elastic_part_only(tmp_path, box):
    """Section forces and energy: zero on the free beam, ``-EA alpha dT`` on the held one."""
    dT, EA = 50.0, 70e9 * 2 * (0.3 + 0.12) * 2e-3
    for name, held, N in (("free", (), 0.0), ("held", common.STANDARD_DOFS, -EA * ALPHA * dT)):
        _, res = _solve(tmp_path, name, job.TIM, box, ISO, [dT, 0, 0, 0, 0, 0], held=held)
        got = [float(r["N"]) for r in _csv(res, "tertiary_results", "elemental", "integrated_section_forces.csv")]
        np.testing.assert_allclose(got, N, rtol=1e-6, atol=1e-6 * EA * ALPHA * dT)
        W = [float(r["total_strain_energy"])
             for r in _csv(res, "tertiary_results", "elemental", "total_strain_energy.csv")]
        np.testing.assert_allclose(W, N**2 / (2 * EA) * L / N_EL, rtol=1e-6, atol=1e-6)


@pytest.mark.parametrize("etype, basis, rtol", [(EB, None, 1e-3), (job.TIM, None, 0.03), (job.MB, ("beam", 0), 0.03)])
def test_a_held_column_buckles_under_heating(tmp_path, monkeypatch, box, etype, basis, rtol):
    """The load factor scales the temperature: ``EA alpha dT = 4 pi^2 EI / L^2`` about the least stiff
    axis (less the shear flexibility). The linear elements are 1.3 to 2.9 % high on this mesh and
    converge with its square."""
    import glob

    write = job._write

    def buckling(jd, *a, **k):
        write(jd, *a, **k)
        with open(os.path.join(jd, "simulation_settings.txt"), "w", encoding="utf-8") as f:
            f.write("[Simulation]\n[Type]\nbuckling\n\n[Buckling]\nenabled = true\nnum_modes = 2\n"
                    "buckling_prestress = linear_static\nbuckling_load_factor = 1.0\n")

    monkeypatch.setattr(job, "_write", buckling)
    try:
        _solve(tmp_path, "b", etype, box, ISO, [1.0, 0, 0, 0, 0, 0], basis, held=common.STANDARD_DOFS)
    except FileNotFoundError:
        pass                                                # a buckling job writes no U_global.csv
    (path,) = glob.glob(str(tmp_path / "res" / "b" / "primary_results" / "modal_results" / "*_buckling_load_factors.txt"))
    dT = np.sort(np.atleast_1d(np.loadtxt(path)))[0]
    K = SolidSectionAnalysis(box).stiffness
    P = 4 * np.pi**2 * K[1, 1] / L**2
    if etype != EB:
        P = P / (1 + P / K[4, 4])                           # shear flexibility, Engesser
    assert K[0, 0] * ALPHA * dT == pytest.approx(P, rel=rtol)


@pytest.mark.parametrize("etype, linear, basis", [
    ("CorotationalTimoshenkoBeamElement3D", job.TIM, None),
    ("CorotationalEulerBernoulliBeamElement3D", EB, None),
    ("CorotationalGeneralisedModeBeamElement3D", job.MB, ("beam", 0))])
def test_corotational_jobs(tmp_path, monkeypatch, box, etype, linear, basis):
    """A small load gives the linear answer; a large temperature gradient rolls the free beam into
    an arc of the free curvature, without section forces."""
    small = [0.02, 0.0, -0.05, 0, 0, 0]
    ref, _ = _solve(tmp_path, "lin", linear, box, ISO, small, basis)
    write = job._write

    def nonlinear(jd, *a, **k):
        write(jd, *a, **k)
        with open(os.path.join(jd, "simulation_settings.txt"), "w", encoding="utf-8") as f:
            f.write(NONLINEAR)

    monkeypatch.setattr(job, "_write", nonlinear)
    got, _ = _solve(tmp_path, "small", etype, box, ISO, small, basis)
    np.testing.assert_allclose(got, ref, atol=2e-4 * np.abs(ref).max())
    kappa = 0.5 / L                                         # half a radian over the beam
    U, _ = _solve(tmp_path, "large", etype, box, ISO, [0.0, 0.0, kappa / ALPHA, 0, 0, 0], basis)
    arc = [np.sin(0.5) / kappa - L, 0.0, -(1 - np.cos(0.5)) / kappa, 0.0, 0.5, 0.0]
    np.testing.assert_allclose(U[-1, :6], arc, atol=5e-3 * L * 0.5)


@pytest.mark.parametrize("etype, basis", [("CorotationalTimoshenkoBeamElement3D", None),
                                          ("CorotationalGeneralisedModeBeamElement3D", ("solid_gbt", 2))])
def test_the_corotational_tangent_is_the_derivative_of_the_force(monkeypatch, composite, etype, basis):
    import test_mode_basis_element as core

    from anisotropic_section_model.section_analysis import SectionAnalysis
    from onedfem.pre_processing.thermal_loads import THERMAL_KEY, ThermalLoad

    an, resp = _response(composite, COMPOSITE, [-100.0, 0.0, 300.0, 0.004, 0.0, 0.0])
    sa = SectionAnalysis.from_solid(an, **({} if basis is None else dict(
        mode_basis=basis[0], mode_basis_modes=basis[1], mode_basis_brazier=True)))
    plain = core._ed

    def ed(t, n_el, s):
        d = plain(t, n_el, s)
        if basis is not None:
            d["extra_dofs"] = np.full(n_el, s.mode_basis.n - 6)
        d[THERMAL_KEY] = (ThermalLoad((), resp),) * n_el
        return d

    monkeypatch.setattr(core, "_ed", ed)
    with core._Job() as jd:
        el = core._elements(etype, sa, 0.5, 1, jd)[0][0]
        n = el._n_dof
        rng = np.random.default_rng(0)
        U = rng.normal(size=n) * 1e-3
        U[[3, 4, 5, 9, 10, 11]] = rng.normal(size=6) * 0.3
        U[12:] *= 0.1
        K = el.tangent_stiffness_matrix(U)
        h = 1e-6 * np.eye(n)
        K_fd = np.array([(el.internal_force_vector(U + d) - el.internal_force_vector(U - d)) / 2e-6 for d in h]).T
        np.testing.assert_allclose(K, K_fd, atol=1e-7 * np.abs(K).max())


def test_parser(tmp_path):
    p = tmp_path / "thermal_load.txt"
    p.write_text("[Material_Expansion]\n[material_id] [alpha_1] [alpha_2] [alpha_3]\n1 1e-6 2e-6 3e-6\n"
                 "[Thermal_Load]\n[element_id] [dT] [dT_dy]\n4 10 1  # cure\n4 5 0\n7 -1 0\n")
    mats, loads = parse_thermal_load_file(str(p))
    assert (mats[1].alpha1, mats[1].alpha2, mats[1].alpha3, mats[1].beta1) == (1e-6, 2e-6, 3e-6, 0.0)
    np.testing.assert_array_equal(loads[4], [15, 1, 0, 0, 0, 0])
    np.testing.assert_array_equal(loads[7], [-1, 0, 0, 0, 0, 0])
    for text, match in (("[Thermal_Load]\n[element_id] [dT]\n0 1\n", "Missing"),
                        (p.read_text().replace("[dT_dy]", "[dT_dz]"), "sub-header"),
                        (p.read_text().replace("7 -1 0", "7 -1"), "Malformed"),
                        (p.read_text().replace("3e-6\n", "3e-6\n1 0 0 0\n"), "duplicate material_id")):
        q = tmp_path / "bad.txt"
        q.write_text(text)
        with pytest.raises(ValueError, match=match):
            parse_thermal_load_file(str(q))


def test_job_types():
    from onedfem.pre_processing.thermal_loads import THERMAL_KEY
    from onedfem.workflow_orchestrator.job_model import _check_thermal_job

    linear = {"types": [job.TIM, "CorotationalTimoshenkoBeamElement3D"], THERMAL_KEY: (object(), None)}
    turning = {**linear, THERMAL_KEY: (None, object())}
    newton = {"type": "static", "_resolved_static_kind": "nonlinear"}
    for ed, settings in ((linear, {"type": "static"}), (linear, {"type": "buckling"}), (turning, newton),
                         ({"types": []}, {"type": "eigen"})):
        _check_thermal_job(ed, settings)
    with pytest.raises(ValueError, match="static load"):
        _check_thermal_job(linear, {"type": "eigen"})
    for settings in ({"type": "static"}, {"type": "buckling"}):
        with pytest.raises(ValueError, match="turn with the element"):
            _check_thermal_job(turning, settings)


def test_refusals(tmp_path, box):
    from onedfem.pre_processing.section_job import attach_section_analyses

    ed = {"ids": np.arange(N_EL), "types": np.array([job.TIM] * N_EL),
          "connectivity": np.column_stack([np.arange(N_EL), np.arange(1, N_EL + 1)])}
    load = [1.0, 0, 0, 0, 0, 0]

    def attach(name, etype=job.TIM, expansions=ISO, elements=None, thin=False, taper=None):
        jd = str(tmp_path / name)
        if thin:
            common.write_job(jd, common.CantileverSpec(L, N_EL, etype, job._box_section(), tip_load=job.TIP))
        else:
            job._write(jd, etype, box, supports=())
        _thermal(jd, expansions, load, elements)
        if taper is not None:
            from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d

            write_section_mesh_2d(os.path.join(jd, "section_mesh_2d.txt"), {1: box, 2: box})   # the end station
            with open(os.path.join(jd, "section_taper.txt"), "w", encoding="utf-8") as f:
                f.write(taper)
        return attach_section_analyses(jd, {**ed, "types": np.array([etype] * N_EL)})

    assert [x is None for x in attach("some", elements=[2])["thermal_load_per_element"]].count(False) == 1
    with pytest.raises(ValueError, match="unknown elements"):
        attach("ids", elements=[N_EL])
    with pytest.raises(ValueError, match="unknown materials"):
        attach("mats", expansions={9: ISO[1]})
    with pytest.raises(ValueError, match="meshed in 2D"):
        attach("thin", thin=True)
    with pytest.raises(ValueError, match="take thermal and moisture loads"):
        attach("reddy", etype="LinearReddyBeamElement3D")
    # both ways a 2D section tapers: a coupling given by value, or two sections of the mesh
    # (the free strains of a tapered section are not available, R24)
    for name, taper in (("taper", "[Section_Taper]\n[element_id] [C_eps_y] [C_eps_z] [C_ky_y] [C_ky_z] [C_kz_y] "
                                  "[C_kz_z] [Q_yy] [Q_yz] [Q_zz]\n2 0 0 0 0 0 0 0 0 0\n"),
                        ("taper_2d", "[Section_Taper_2D]\n[element_id] [section_start] [section_end] [distance]\n"
                                     "2 1 2 0.02\n")):
        with pytest.raises(ValueError, match=r"section with a taper are not available; elements: \[2\]"):
            attach(name, elements=[2], taper=taper)
