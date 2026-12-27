"""Geometric stiffness of the mode-basis element (R23 section 6, provider contract 3.19).

``K_sigma`` of ``LinearGeneralisedModeBeamElement3D`` contracts the provider's geometric
tensor with the element's own strains ``[q'; q]``. On the beam basis a column buckles at
the Timoshenko element's load; on a basis with the section's local fields a square tube
buckles as four plates, at the GBT element's load on the same section when the prebuckling
state is uniform compression, and lower when the supports hold the section's in-plane
motion while it is loaded (the restrained Poisson expansion puts hoop compression at the
ends, which the tensor carries and the GBT element's rigid-section terms do not).
"""

from __future__ import annotations

import os
import sys

import numpy as np
import pytest
import scipy.linalg as sla

asm = pytest.importorskip("anisotropic_section_model")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid import mode_basis as _provider_basis  # noqa: E402

if "geometric_tensor" not in getattr(_provider_basis.ModeBasis, "__dataclass_fields__", {}):
    pytest.skip("the section provider has no geometric tensor (contract 3.19)", allow_module_level=True)

from test_mode_basis_element import MB, TIM, _elements, _Job, _solid  # noqa: E402


def _null(rows: np.ndarray) -> np.ndarray:
    _, s, Vt = np.linalg.svd(rows)
    return Vt[int(np.sum(s > 1e-10 * s.max())):].T


def _assemble(els, n, matrix):
    """Sum ``matrix(el, g)`` over the elements, ``g`` each one's global DOFs."""
    A = np.zeros((n, n))
    for el in els:
        g = el.assemble_global_dof_indices()
        A[np.ix_(g, g)] += matrix(el, g)
    return A


def column(etype, sa, L, n_el, support=None, prebuckling="supported", n_lowest=3):
    """Lowest buckling loads of a column under a unit end compression.

    ``support=None`` is a cantilever (the root's six plane-section motions held);
    ``"fork"`` holds the basis' fork rows at both ends, and the axial motion at the root.
    ``prebuckling="free"`` takes the prebuckling state from the cantilever's supports, so
    the section is free to expand in its plane while it is loaded.
    """
    with _Job() as jr:
        els, dpn = _elements(etype, sa, L, n_el, jr)
        n = dpn * (n_el + 1)
        K = _assemble(els, n, lambda el, g: el.element_stiffness_matrix().K_e)
        root = np.eye(dpn)[:6]
        blocks = [np.eye(dpn)] * (n_el + 1)
        blocks[0] = _null(root)
        if support == "fork":
            rows = els[0].mode_basis.support_rows("fork")
            blocks[0], blocks[-1] = _null(np.vstack([np.eye(dpn)[:1], rows])), _null(rows)
        T = sla.block_diag(*blocks)
        F = np.zeros(n)
        F[dpn * n_el] = -1.0
        Tp = T
        if prebuckling == "free":
            Tp = sla.block_diag(_null(root), *([np.eye(dpn)] * n_el))
        U = Tp @ np.linalg.solve(Tp.T @ K @ Tp, Tp.T @ F)
        Kg = _assemble(els, n, lambda el, g: el.linear_geometric_stiffness_matrix(U[g]))
    mu = sla.eigh(-T.T @ Kg @ T, T.T @ K @ T, eigvals_only=True)
    return np.sort(1.0 / mu[mu > 1e-12 * mu.max()])[:n_lowest], els, U, Kg


@pytest.fixture(scope="module")
def beam_section():
    return SectionAnalysis.from_solid(_solid(), mode_basis="beam", mode_basis_geometric_tensor=True)


def test_a_column_on_the_beam_basis_buckles_at_the_timoshenko_load(beam_section):
    """Cantilever, L = 4 m: both bending directions within 0.2 % of the Timoshenko element
    on the same 6 x 6 (the difference is the basis' end layer at the root, R23 section 5)."""
    ref = column(TIM, beam_section, 4.0, 32, n_lowest=2)[0]
    got = column(MB, beam_section, 4.0, 32, n_lowest=2)[0]
    np.testing.assert_allclose(got, ref, rtol=2e-3)


def test_geometric_stiffness_is_symmetric_and_linear_in_the_state(beam_section):
    with _Job() as jr:
        els, _ = _elements(MB, beam_section, 1.0, 1, jr)
    el = els[0]
    rng = np.random.default_rng(3)
    u, v = rng.standard_normal((2, el._n_dof)) * 1e-4
    Ku, Kv = el.linear_geometric_stiffness_matrix(u), el.linear_geometric_stiffness_matrix(v)
    scale = np.abs(Ku).max()
    np.testing.assert_allclose(Ku, Ku.T, atol=1e-12 * scale)
    np.testing.assert_allclose(el.linear_geometric_stiffness_matrix(2.0 * u - 3.0 * v), 2.0 * Ku - 3.0 * Kv,
                               atol=1e-10 * scale)
    assert not el.linear_geometric_stiffness_matrix(np.zeros(el._n_dof)).any()
    with pytest.raises(ValueError, match="element DOFs"):
        el.linear_geometric_stiffness_matrix(np.zeros(3))


def test_a_rigid_translation_of_the_buckled_shape_costs_nothing(beam_section):
    """Under compression the transverse rigid translations have no geometric stiffness
    (``q'`` vanishes) and the lateral ``q'q'`` terms are the axial force."""
    with _Job() as jr:
        els, _ = _elements(MB, beam_section, 0.5, 1, jr)
        el = els[0]
        K = el.element_stiffness_matrix().K_e
    free = np.arange(6, el._n_dof)
    U = np.zeros(el._n_dof)
    F = np.zeros(el._n_dof)
    F[6] = -1.0
    U[free] = np.linalg.solve(K[np.ix_(free, free)], F[free])
    Kg = el.linear_geometric_stiffness_matrix(U)
    for k in (1, 2):
        rigid = np.zeros(el._n_dof)
        rigid[list(el.field_columns(k))] = 1.0
        assert rigid @ Kg @ rigid == pytest.approx(0.0, abs=1e-9)
        shear = np.zeros(el._n_dof)
        shear[el.field_columns(k)[1]] = 1.0                 # unit lateral step over the element
        assert shear @ Kg @ shear == pytest.approx(-1.0 / el.L, rel=1e-6)


def test_refuses_a_basis_without_the_tensor():
    sa = SectionAnalysis.from_solid(_solid(), mode_basis="beam")
    with _Job() as jr:
        els, _ = _elements(MB, sa, 1.0, 1, jr)
    with pytest.raises(ValueError, match="no geometric tensor"):
        els[0].linear_geometric_stiffness_matrix(np.zeros(els[0]._n_dof))


def test_a_basis_with_per_force_geometric_stiffness_maps_to_the_beam_axes():
    """``mode_basis.geometric`` (contract 3.16) needs its force index mapped with the forces;
    the round trip through 1d-fem's beam axes returns the provider's own."""
    from onedfem.sections import from_provider, to_provider

    sa = SectionAnalysis.from_solid(_solid(), mode_basis="beam", mode_basis_geometric=True)
    back = to_provider(from_provider(sa))
    np.testing.assert_allclose(back.mode_basis.geometric, sa.mode_basis.geometric, atol=1e-12)
    np.testing.assert_allclose(back.mode_basis.stiffness, sa.mode_basis.stiffness, rtol=1e-12, atol=1e-6)
    beam = from_provider(sa).mode_basis
    # an axial force first in both orders: its geometric stiffness is untouched by the map
    assert np.abs(beam.geometric).max() == pytest.approx(np.abs(sa.mode_basis.geometric).max(), rel=1e-12)


@pytest.mark.slow
def test_square_tube_buckles_as_four_plates():
    """Square tube 0.3 m, t = 2 mm, four half-waves between forks, solid GBT basis of four
    modes on a 2D mesh. About uniform compression the load is the GBT element's on the same
    section (0.1 %), 6 % above the plate value on this coarse wall mesh as the basis' own
    sine-wave solution is. With the forks in place while the load is applied the load is
    lower: the walls cannot expand sideways at the ends."""
    from test_gbt_buckling import GBT, _pinned_column, box

    from anisotropic_section_model.solid.mesh import SectionMesh
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    b, t, modes = 0.3, 2e-3, 4
    tw = box(b, b, t, n_sub=4)
    an = SolidSectionAnalysis(SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=8))
    plate = 4 * np.pi**2 * 70e9 / (12 * (1 - 0.3**2)) * (t / b) ** 2 * 4 * b * t
    gbt = _pinned_column(GBT, SectionAnalysis.from_solid(an, gbt_modes=modes), 4 * b, 16, modes)[0][0]
    sa = SectionAnalysis.from_solid(an, mode_basis="solid_gbt", mode_basis_modes=modes,
                                    mode_basis_geometric_tensor=True)
    free = column(MB, sa, 4 * b, 32, support="fork", prebuckling="free")[0][0]
    held = column(MB, sa, 4 * b, 32, support="fork")[0][0]
    assert free == pytest.approx(gbt, rel=2e-3)
    assert 1.0 < free / plate < 1.08
    assert 0.75 * free < held < 0.95 * free


def _buckling_job(tmp_path, name, etype, mesh, rows=None):
    """Lowest load factors of the cantilever job of ``test_mode_basis_job`` under a unit tip compression."""
    import glob
    import logging

    import test_mode_basis_job as job

    from onedfem.workflow_orchestrator.run_job import process_job

    jd = str(tmp_path / "jobs" / name)
    job._write(jd, etype, mesh, rows, supports=())
    with open(os.path.join(jd, "point_load.txt"), "w", encoding="utf-8") as f:
        f.write("[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n" f"{job.L} 0 0 -1 0 0 0 0 0\n")
    with open(os.path.join(jd, "simulation_settings.txt"), "w", encoding="utf-8") as f:
        f.write("[Simulation]\n[Type]\nbuckling\n\n[Buckling]\nenabled = true\nnum_modes = 2\n"
                "buckling_prestress = linear_static\nbuckling_load_factor = 1.0\n")
    res = job.common.results_dir(str(tmp_path / "res" / name))
    logging.getLogger().setLevel(logging.WARNING)
    process_job(jd, res, {}, {}, force_serial=True, max_processes_per_job=1)
    (path,) = glob.glob(os.path.join(res, "primary_results", "modal_results", "*_buckling_load_factors.txt"))
    return np.sort(np.atleast_1d(np.loadtxt(path)))[:2]


def test_a_buckling_job_builds_the_tensor_and_matches_the_timoshenko_job(tmp_path):
    """``[Type] buckling`` makes the job's mode bases carry the geometric tensor; a static job
    leaves it out (it costs ``2n`` prestress assemblies over the section mesh)."""
    import test_mode_basis_job as job

    from anisotropic_section_model.solid.mesh import SectionMesh
    from onedfem.pre_processing.section_job import attach_section_analyses
    from onedfem.workflow_orchestrator.job_model import _needs_geometric_stiffness

    tw = job.common.build_analysis(job._box_section())
    mesh = SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=6)
    ref = _buckling_job(tmp_path, "tim", TIM, mesh)
    got = _buckling_job(tmp_path, "beam", MB, mesh, job._rows("beam", 0))
    np.testing.assert_allclose(got, ref, rtol=2e-3)

    assert _needs_geometric_stiffness({"type": "buckling"})
    assert _needs_geometric_stiffness({"type": "static", "static": {"second_order": "p_delta"}})
    assert not _needs_geometric_stiffness({"type": "static"})
    assert not _needs_geometric_stiffness({"type": "eigen"})
    ed = {"ids": np.arange(job.N_EL), "types": np.array([MB] * job.N_EL),
          "connectivity": np.column_stack([np.arange(job.N_EL), np.arange(1, job.N_EL + 1)])}
    jd = str(tmp_path / "jobs" / "beam")
    plain = attach_section_analyses(jd, ed)["section_analysis_per_element"][0].mode_basis
    full = attach_section_analyses(jd, ed, geometric_stiffness=True)["section_analysis_per_element"][0].mode_basis
    assert plain.geometric_tensor is None
    assert full.geometric_tensor.shape == (2 * full.n,) * 3
