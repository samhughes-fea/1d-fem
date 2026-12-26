"""Section stresses and ply failure of mode-basis beams (R23 step 5, E4a).

``section_stresses.csv`` and ``ply_failure.csv`` of ``LinearGeneralisedModeBeamElement3D`` jobs
come from the amplitudes of every field of the basis. On the beam basis they are the Timoshenko
element's on the same 2D section; on richer bases they carry the section forces of the tip loads
and add the restrained warping of a clamp. The corotational element gives the state of its
deformation, whatever its rigid rotation.
"""

from __future__ import annotations

import csv
import inspect
import os

import numpy as np
import pytest

asm = pytest.importorskip("anisotropic_section_model")
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402

if "modes" not in inspect.signature(SolidSectionAnalysis.point_stresses).parameters:
    pytest.skip("the section provider recovers no mode-basis states", allow_module_level=True)

import test_mode_basis_job as job  # noqa: E402

from onedfem.pre_processing.parsing.ply_strength_parser import format_ply_strength_file  # noqa: E402

STRESS = ["sigma_xx", "sigma_yy", "sigma_zz", "tau_yz", "tau_xz", "tau_xy"]
CRITERIA = ["max_stress", "tsai_wu", "hashin", "puck"]


@pytest.fixture(scope="module")
def box_mesh():
    from anisotropic_section_model.solid.mesh import SectionMesh

    tw = job.common.build_analysis(job._box_section())
    return SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=6)


@pytest.fixture(scope="module")
def solved(tmp_path_factory, box_mesh):
    """``run(name, etype, rows, supports)``: the job's result directory, each job solved once."""
    from anisotropic_section_model.ply_failure import material_strength

    tmp = tmp_path_factory.mktemp("stresses")
    done: dict = {}
    write = job._write

    def with_strengths(jd, *args, **kwargs):
        write(jd, *args, **kwargs)
        strength = material_strength(Xt=300e6, Xc=300e6, Yt=300e6, Yc=300e6, S12=170e6)
        with open(os.path.join(jd, "ply_strength.txt"), "w", encoding="utf-8") as f:
            f.write(format_ply_strength_file({1: strength}))

    def run(name, etype, rows=None, supports=()):
        if name not in done:
            with pytest.MonkeyPatch.context() as mp:
                mp.setattr(job, "_write", with_strengths)
                job._run(tmp, name, etype, box_mesh, rows, supports)
            done[name] = str(tmp / "res" / name)
        return done[name]

    return run


def _table(res, *path):
    with open(os.path.join(res, "secondary_results", *path), newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _stresses(res):
    """``(N_EL, points, 6)`` section-axes stresses at the element mid-points."""
    rows = _table(res, "section_stresses", "section_stresses.csv")
    return np.array([[float(r[c]) for c in STRESS] for r in rows]).reshape(job.N_EL, -1, 6)


def test_beam_basis_gives_the_timoshenko_stresses(solved):
    tim = _stresses(solved("tim", job.TIM))
    mb = _stresses(solved("beam", job.MB, job._rows("beam", 0)))
    assert mb.shape == tim.shape
    inner = slice(2, -2)                                   # end layers of the free warping aside
    np.testing.assert_allclose(mb[inner], tim[inner], atol=3e-3 * np.abs(tim).max())


def test_beam_basis_gives_the_timoshenko_ply_exposures(solved):
    def worst(name, *args):
        rows = _table(solved(name, *args), "ply_failure", "ply_failure_summary.csv")
        return {(int(r["element_id"]), r["criterion"]): float(r["exposure"]) for r in rows}

    tim, mb = worst("tim", job.TIM), worst("beam", job.MB, job._rows("beam", 0))
    assert {k[0] for k in mb} == set(range(job.N_EL))
    for e in range(2, job.N_EL - 2):
        for c in CRITERIA:
            assert mb[e, c] == pytest.approx(tim[e, c], rel=1e-2)


@pytest.mark.parametrize("basis, modes", [("solid_gbt", 2), ("spectral", 4)])
def test_stresses_carry_the_tip_loads_and_the_clamp(solved, box_mesh, basis, modes):
    s = _stresses(solved(basis, job.MB, job._rows(basis, modes), ("Q*",)))
    pts = SolidSectionAnalysis(box_mesh)._points
    w, y, z = (np.array([getattr(p, a) for p in pts]) for a in ("weight", "y", "z"))
    Fx, Fy, Fz, Mx, My, Mz = job.TIP
    k = job.N_EL // 2
    arm = job.L * (1.0 - (k + 0.5) / job.N_EL)
    got = [w @ s[k, :, 0], w @ s[k, :, 5], w @ s[k, :, 4], w @ (y * s[k, :, 4] - z * s[k, :, 5]),
           w @ (z * s[k, :, 0]), -w @ (y * s[k, :, 0])]
    ref = [Fx, Fy, Fz, Mx, My - Fz * arm, Mz + Fy * arm]
    scale = np.r_[np.full(3, abs(Fz)), np.full(3, abs(ref[4]))]
    np.testing.assert_allclose(np.array(got) / scale, np.array(ref) / scale, atol=1e-4)
    beam = _stresses(solved("beam", job.MB, job._rows("beam", 0)))
    assert np.abs(s[0, :, 1]).max() > 3.0 * np.abs(beam[k, :, 1]).max()   # hoop stress of the held Poisson strain


def test_corotational_state_leaves_the_rigid_rotation_out(monkeypatch):
    import test_mode_basis_corotational as cr
    import test_mode_basis_element as core
    from anisotropic_section_model.section_analysis import SectionAnalysis

    from onedfem.post_processing.solid.element_recovery import element_recovery_state
    from onedfem.pre_processing.element_library.nonlinear.large_rotations.corotational.corotational_section import (
        rotation_exp,
    )

    solid = core._solid(30.0)
    sa = SectionAnalysis.from_solid(solid, mode_basis="solid_gbt", mode_basis_modes=2, mode_basis_brazier=True)
    el, job_dir = cr._element(monkeypatch, sa)
    try:
        n = el._n_dof
        small = np.random.default_rng(4).normal(size=n) * 1e-7
        ref = element_recovery_state(el, small, 0.0, solid)
        assert set(ref) == {"mode_basis", "modes"}
        np.testing.assert_allclose(ref["modes"], el.strain_operator(0.0) @ el.local_deformation(small), rtol=1e-12)
        s = np.array([p.stress for p in solid.point_stresses(**ref)])
        # the deformed element turned rigidly by 0.6 rad about a skew axis
        axis = np.array([0.3, -0.5, 0.4]) * 0.6 / np.linalg.norm([0.3, -0.5, 0.4])
        R = rotation_exp(axis)
        x = np.array([[0.0, 0.0, 0.0], [el.L, 0.0, 0.0]])
        turned = small.copy()
        for a, c in enumerate((0, 6)):
            turned[c:c + 3] = R @ (x[a] + small[c:c + 3]) - x[a]
            turned[c + 3:c + 6] = _log(R @ rotation_exp(small[c + 3:c + 6]))
        t = np.array([p.stress for p in solid.point_stresses(**element_recovery_state(el, turned, 0.0, solid))])
        np.testing.assert_allclose(t, s, atol=1e-5 * np.abs(s).max())
        assert np.abs(s).max() > 0.0
    finally:
        job_dir.__exit__(None, None, None)


def _log(R):
    a = np.arccos(np.clip(0.5 * (np.trace(R) - 1.0), -1.0, 1.0))
    return a / (2.0 * np.sin(a)) * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
