"""Corotational mode-basis beam: large rotations and Brazier flattening (R23 step 4, E3c).

- The element's tangent is the derivative of its internal force, a rigid motion carries no
  force, and the tangent at rest is the linear element's stiffness.
- On the beam basis a cantilever bent to a large tip deflection follows the corotational
  Timoshenko element on the same 2D section.
- An isotropic tube (a 24-sided polygon meshed in 2D) under a tip moment, on the solid GBT
  basis with the ovalisation pair: the bending stiffness falls by Brazier's ``1.5 zeta``,
  ``zeta = (1 - nu^2) kappa^2 R^4 / t^2`` (Brazier 1927), against the same beam without the
  Brazier terms.
"""

from __future__ import annotations

import csv
import logging
import os
import sys

import numpy as np
import pytest

asm = pytest.importorskip("anisotropic_section_model")
from anisotropic_section_model.solid import mode_basis as _mode_basis  # noqa: E402

if "brazier" not in getattr(_mode_basis.ModeBasis, "__dataclass_fields__", {}):
    pytest.skip("the section provider's mode basis has no Brazier terms (contract 3.19)", allow_module_level=True)

import test_gbt_brazier as tube  # noqa: E402
import test_mode_basis_element as core  # noqa: E402
import test_mode_basis_job as job  # noqa: E402

from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402

CR = "CorotationalGeneralisedModeBeamElement3D"
CR_TIM = "CorotationalTimoshenkoBeamElement3D"


def _element(monkeypatch, sa, L=0.5):
    """One corotational element on ``sa`` (the linear element's helper, with the extra DOFs set)."""
    ed = core._ed

    def with_extras(etype, n_el, s):
        d = ed(etype, n_el, s)
        d["extra_dofs"] = np.full(n_el, s.mode_basis.n - 6)
        return d

    monkeypatch.setattr(core, "_ed", with_extras)
    job_dir = core._Job()
    els, _ = core._elements(CR, sa, L, 1, job_dir.__enter__())
    return els[0], job_dir


@pytest.mark.parametrize("basis, modes", [("beam", 0), ("solid_gbt", 2)])
def test_tangent_rigid_motion_and_linear_limit(monkeypatch, basis, modes):
    import onedfem.pre_processing.element_library.nonlinear.large_rotations.corotational.corotational_section as cs

    rotation_exp = cs.rotation_exp

    sa = SectionAnalysis.from_solid(core._solid(30.0), mode_basis=basis, mode_basis_modes=modes,
                                    mode_basis_brazier=True)
    el, job_dir = _element(monkeypatch, sa)
    try:
        n = el._n_dof
        rng = np.random.default_rng(0)
        U = rng.normal(size=n) * 1e-3
        U[[3, 4, 5, 9, 10, 11]] = rng.normal(size=6) * 0.3
        U[12:] = rng.normal(size=n - 12) * 1e-4
        K = el.tangent_stiffness_matrix(U)
        K_fd = np.zeros((n, n))
        for j in range(n):
            d = np.zeros(n)
            d[j] = 1e-6
            K_fd[:, j] = (el.internal_force_vector(U + d) - el.internal_force_vector(U - d)) / 2e-6
        scale = np.abs(K).max()
        np.testing.assert_allclose(K, K_fd, atol=1e-7 * scale)
        np.testing.assert_allclose(K, K.T, atol=1e-12 * scale)

        theta = np.array([0.4, -0.7, 0.9])
        x2 = np.array([0.5, 0.0, 0.0])
        rigid = np.zeros(n)
        rigid[0:3] = [0.1, 0.2, 0.3]
        rigid[6:9] = rotation_exp(theta) @ x2 - x2 + rigid[0:3]
        rigid[3:6] = rigid[9:12] = theta
        assert np.abs(el.internal_force_vector(rigid)).max() < 1e-9 * scale

        K_lin = np.asarray(el.element_stiffness_matrix().K_e)
        np.testing.assert_allclose(el.tangent_stiffness_matrix(np.zeros(n)), K_lin, atol=1e-10 * np.abs(K_lin).max())
    finally:
        job_dir.__exit__()


def test_each_section_force_lands_in_its_second_order_term(monkeypatch):
    """Shears of the plane section are the terms ``V_y``, ``V_z``, and moments are ``S_z = M_y``, ``S_y = -M_z`` (R7).

    Equations; the tolerance 1e-6 of the force leaves round-off and the section solution's own.
    """
    sa = SectionAnalysis.from_solid(core._solid(), mode_basis="beam", mode_basis_brazier=True)
    el, job_dir = _element(monkeypatch, sa)
    try:
        for strain, terms in (((7,), {4: 1}), ((8,), {5: 1}), ((10,), {2: 4}), ((11,), {1: -5})):
            U = np.zeros(el._n_dof)
            U[list(strain)] = 1e-3
            if strain[0] >= 10:                        # equal and opposite rotations: no shear strain at the centre
                U[strain[0] - 6] = -1e-3
            F = el._D_q[:6] @ el.strain_operator(0.0) @ U
            c = el._geometric_state(0.0, U)[1]
            for term, force in terms.items():
                f = np.sign(force) * F[abs(force)] if term in (1, 2) else F[strain[0] - 6]
                assert abs(f) > 0.0
                assert c[term] == pytest.approx(f, abs=1e-6 * np.abs(F).max())
    finally:
        job_dir.__exit__()


@pytest.mark.parametrize("basis, modes", [("beam", 0), ("solid_gbt", 2)])
def test_gauss_point_energy_is_the_local_energy(monkeypatch, basis, modes):
    """The energy at the Gauss point (PP-007), Brazier terms included, against the work of the local force
    from rest (numerics: the energy has degree four, so four points along a straight path are exact).
    Tolerance 1e-3: the quadratic strains are averaged over the element."""
    sa = SectionAnalysis.from_solid(core._solid(30.0), mode_basis=basis, mode_basis_modes=modes,
                                    mode_basis_brazier=True)
    el, job_dir = _element(monkeypatch, sa)
    try:
        rng = np.random.default_rng(2)
        U = np.zeros(el._n_dof)
        U[6:12] = [1e-4, 0.0, 0.0, 0.05, 0.02, 0.03]
        U[12:] = rng.normal(size=el._n_dof - 12) * 1e-3
        p = el.local_deformation(U)
        gauss = el.element_stiffness_matrix().gauss_data
        got = sum(w * gp.weight * gp.jacobian for gp, (_, _, w) in zip(gauss, el.gauss_point_states(U, gauss)))
        x, w = np.polynomial.legendre.leggauss(4)
        work = sum(0.5 * b * p @ el._local_force_and_tangent(0.5 * (1 + a) * p)[0] for a, b in zip(x, w))
        assert got == pytest.approx(work, rel=1e-3)
    finally:
        job_dir.__exit__()


def test_a_basis_without_brazier_terms_is_refused(monkeypatch):
    sa = SectionAnalysis.from_solid(core._solid(), mode_basis="beam")
    with pytest.raises(ValueError, match="Brazier"):
        el, job_dir = _element(monkeypatch, sa)
        job_dir.__exit__()


_NL = tube._NL


def _run(tmp_path, name, etype, section, mesh, length, n_el, tip, rows=None):
    """Nodal ``U`` of a cantilever job on the 2D section ``mesh``, every field held at the root."""
    from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d
    from onedfem.workflow_orchestrator.run_job import process_job

    common = job.common
    jd = str(tmp_path / "jobs" / name)
    common.write_job(jd, common.CantileverSpec(length, n_el, etype, section, tip_load=tip))
    for f in ("section_geometry.txt", "laminate.txt"):
        os.remove(os.path.join(jd, f))
    write_section_mesh_2d(os.path.join(jd, "section_mesh_2d.txt"), {1: mesh})
    if rows is not None:
        with open(os.path.join(jd, "element_section.txt"), "w", encoding="utf-8") as f:
            f.write("[Element_Section]\n[element_id] [section_id] [basis] [modes]\n"
                    + "".join(f"{e} 1 {rows[0]} {rows[1]}\n" for e in range(n_el)))
    dofs = list(common.STANDARD_DOFS) + (["Q*"] if rows is not None else [])
    with open(os.path.join(jd, "prescribed_displacement.txt"), "w", encoding="utf-8") as f:
        f.write("[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n")
        f.writelines(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(dofs))
    with open(os.path.join(jd, "simulation_settings.txt"), "w", encoding="utf-8") as f:
        f.write(_NL)
    res = common.results_dir(str(tmp_path / "res" / name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(n_el + 1, -1)


def test_large_deflection_on_the_beam_basis_follows_corotational_timoshenko(tmp_path):
    """A tip force that bends the box cantilever to a tip deflection of about a third of its length."""
    from anisotropic_section_model.solid.mesh import SectionMesh

    section = job._box_section()
    tw = job.common.build_analysis(section)
    mesh = SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=6)
    sa = SectionAnalysis.from_solid(core._solid(), mode_basis="beam")
    EI = np.linalg.inv(np.asarray(sa.stiffness))[3, 3] ** -1          # flap bending, frame B
    L, n_el = 8.0, 16
    P = 0.4 * EI / L ** 2
    tim = _run(tmp_path, "tim", CR_TIM, section, mesh, L, n_el, [0, 0, P, 0, 0, 0])[-1, :6]
    mb = _run(tmp_path, "mb", CR, section, mesh, L, n_el, [0, 0, P, 0, 0, 0], rows=("beam", 0))[-1, :6]
    assert 0.25 * L < abs(tim[2]) < 0.45 * L and abs(tim[0]) > 0.03 * L     # well past the linear range
    np.testing.assert_allclose(mb[[0, 2, 4]], tim[[0, 2, 4]], rtol=1e-2)      # the root holds the warping too


def test_tube_softens_as_brazier(tmp_path, monkeypatch):
    from anisotropic_section_model.solid.mesh import SectionMesh

    import onedfem.pre_processing.element_library.nonlinear.large_rotations.corotational.corotational_section as cs

    sys.path.insert(0, os.path.join(tube.HERE, "..", "examples", "_shared"))
    common, section = tube._tube()
    tw = common.build_analysis(section)
    mesh = SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=1)
    M = 1.0e4                                   # zeta about 1.2 %
    k = tube.N_EL // 2
    dx = tube.L / tube.N_EL

    def curvature(name):
        U = _run(tmp_path, name, CR, section, mesh, tube.L, tube.N_EL, [0, 0, 0, 0, M, 0], rows=("solid_gbt", 2))
        return (U[k + 1, 4] - U[k - 1, 4]) / (2 * dx), np.abs(U[k, 6:]).max()

    kappa, a = curvature("brazier")
    theory = (1 - tube.NU ** 2) * kappa ** 2 * tube.R ** 4 / tube.T_WALL ** 2

    setup = cs.CorotationalGeneralisedModeBeamElement3D._cr_setup

    def without_brazier(self):
        setup(self)
        self._brazier = None

    monkeypatch.setattr(cs.CorotationalGeneralisedModeBeamElement3D, "_cr_setup", without_brazier)
    kappa0, a0 = curvature("rigid_section")
    assert a0 < 0.05 * a                        # only the Poisson fields move without the terms
    assert kappa0 / kappa == pytest.approx(1 - 1.5 * theory, abs=0.1 * 1.5 * theory)


def test_lateral_torsional_buckling_under_uniform_moment(monkeypatch):
    """EL-017 (equations): a fork-supported strip (0.02 x 0.2 m, 4 m, 16 elements) under equal end moments about its
    strong axis buckles laterally at ``M0 = pi / L sqrt(EI_z GJ)`` (Timoshenko and Gere), with the section's own
    ``EI_z`` and ``GJ``; the linear buckling problem leaves out the prebuckling deflection, as M0 does. Tolerance
    1 %: the mesh along the beam gives 0.4 %. With the section forces in the basis' order it was 1.8 times M0."""
    from anisotropic_section_model.solid.mesh import SectionMesh
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
    from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
    import scipy.linalg as sla

    E, nu = 70e9, 0.3
    G = E / (2.0 * (1.0 + nu))
    mat = card_from_constants(E, E, G, nu, G, G, 0.0)
    t, h, L, n_el = 0.02, 0.2, 4.0, 16
    strip = MidlineGeometry({1: (0.0, -h / 2), 2: (0.0, h / 2)}, [MidlineWall(1, 1, 2, 1)])
    lam = WallLaminate([make_ply(mat, t / 2, 0.0), make_ply(mat, t / 2, 0.0)])
    sa = SectionAnalysis.from_solid(SolidSectionAnalysis(SectionMesh.from_thin_walled(strip, {1: lam}, elements_along=12)),
                                    mode_basis="beam", mode_basis_brazier=True)
    ed = core._ed

    def with_extras(etype, n, s):
        d = ed(etype, n, s)
        d["extra_dofs"] = np.full(n, s.mode_basis.n - 6)
        return d

    monkeypatch.setattr(core, "_ed", with_extras)
    with core._Job() as jr:
        els, dpn = core._elements(CR, sa, L, n_el, jr)
        n = dpn * (n_el + 1)
        K = np.zeros((n, n))
        for el in els:
            g = el.assemble_global_dof_indices()
            K[np.ix_(g, g)] += el.element_stiffness_matrix().K_e
        F = np.zeros(n)
        F[4], F[dpn * n_el + 4] = -1.0, 1.0
        free = np.setdiff1d(np.arange(n), [0, 1, 2, 3, dpn * n_el + 1, dpn * n_el + 2, dpn * n_el + 3])
        U = np.zeros(n)
        U[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])
        Ks = np.zeros((n, n))
        for el in els:
            g = el.assemble_global_dof_indices()
            Ks[np.ix_(g, g)] += np.asarray(el.linear_geometric_stiffness_matrix(U[g]))
    w = sla.eigvals(K[np.ix_(free, free)], -0.5 * (Ks + Ks.T)[np.ix_(free, free)])
    w = w[np.isfinite(w)]
    w = np.abs(w[np.abs(w.imag) < 1e-6 * np.abs(w.real)].real)
    flex = np.diag(np.linalg.inv(np.asarray(sa.stiffness)))            # frame B: EI_z at 3, GJ at 5
    M0 = np.pi / L * np.sqrt(1.0 / flex[3] / flex[5])
    assert w.min() == pytest.approx(M0, rel=1e-2)
