"""Mode-basis beams with a section per element: bases aligned between sections (R23 step 4, E3d).

A tapered box cantilever of ``LinearGeneralisedModeBeamElement3D``, each element on the 2D
section of its own station. Neighbouring elements share the amplitudes of their fields, so the
job turns each section's basis to continue its neighbour's (``align_mode_basis_sections``,
the provider's ``align_mode_basis``). With diaphragms at both ends the solid GBT and spectral
bases then follow the Timoshenko elements on the same sections; without the turn the twist is
several times off.
"""

from __future__ import annotations

import dataclasses
import os

import numpy as np
import pytest

asm = pytest.importorskip("anisotropic_section_model")
pytest.importorskip("anisotropic_section_model.mode_basis_alignment",
                    reason="the section provider has no align_mode_basis (contract 3.20)")

import test_mode_basis_job as job  # noqa: E402

import onedfem.pre_processing.section_job as section_job  # noqa: E402

MODE_BASIS_ALIGNMENT_KEY = section_job.MODE_BASIS_ALIGNMENT_KEY
align_mode_basis_sections = section_job.align_mode_basis_sections
attach_section_analyses = section_job.attach_section_analyses

SLOPE = -0.02          # rate of the section's depth scale along the beam, per metre


@pytest.fixture(scope="module")
def box_mesh():
    from anisotropic_section_model.solid.mesh import SectionMesh

    tw = job.common.build_analysis(job._box_section())
    return SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=6)


def _station_meshes(mesh, slope=SLOPE):
    """``{section_id: mesh}`` of each element's mid station: the depth scaled by ``1 + slope x``."""
    out = {}
    for e in range(job.N_EL):
        scale = np.ones(mesh.nodes.shape[1])
        scale[-1] = 1.0 + slope * (e + 0.5) * job.L / job.N_EL
        out[e + 1] = dataclasses.replace(mesh, nodes=mesh.nodes * scale)
    return out


def _rows(basis=None, modes=0, n_modes=None):
    head = "[Element_Section]\n[element_id] [section_id]" + (" [basis] [modes]\n" if basis else "\n")
    n_modes = n_modes or {}
    return head + "".join(f"{e} {e + 1}" + (f" {basis} {n_modes.get(e, modes)}\n" if basis else "\n")
                          for e in range(job.N_EL))


_write_prismatic = job._write


def _write(jd, etype, mesh, rows, diaphragms=False):
    from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d

    _write_prismatic(jd, etype, mesh, rows, supports=())
    write_section_mesh_2d(os.path.join(jd, "section_mesh_2d.txt"), _station_meshes(mesh))
    if diaphragms:
        with open(os.path.join(jd, "mode_basis_support.txt"), "w", encoding="utf-8") as f:
            f.write(f"[Mode_Basis_Support]\n[node_id] [kind]\n0 diaphragm\n{job.N_EL} diaphragm\n")


def _tip(tmp_path, monkeypatch, name, etype, mesh, rows, diaphragms=False):
    monkeypatch.setattr(job, "_write", lambda jd, et, m, r, supports: _write(jd, et, m, r, diaphragms))
    return job._run(tmp_path, name, etype, mesh, rows, supports=())[-1, :6]


def test_the_walk_turns_a_scrambled_basis_back(box_mesh):
    """Two elements on one section, the second's fields swapped and one sign changed: the
    walk turns it back to the first's, and a third element on the second's section shares it."""
    from anisotropic_section_model.section_analysis import SectionAnalysis
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    a = SectionAnalysis.from_solid(SolidSectionAnalysis(box_mesh), mode_basis="solid_gbt", mode_basis_modes=2)
    k = a.mode_basis.n - 6
    assert k >= 2
    R = np.eye(k)[::-1].copy()
    R[0] *= -1.0
    b = dataclasses.replace(a, mode_basis=a.mode_basis.rotated(R))
    assert not np.allclose(b.mode_basis.stiffness, a.mode_basis.stiffness)
    conn = [[0, 1], [1, 2], [2, 3]]
    out, info = align_mode_basis_sections((a, b, b), conn)
    assert out[0] is a and out[2] is out[1]
    assert sorted(info) == [1, 2] and info[1]["reference"] == 0 and info[1]["match"] > 0.999
    scale = np.abs(a.mode_basis.stiffness).max()
    np.testing.assert_allclose(out[1].mode_basis.stiffness, a.mode_basis.stiffness, atol=1e-9 * scale)
    np.testing.assert_allclose(info[1]["transform"][6:, 6:], R.T, atol=1e-6)
    # elements that are no neighbours, and ones left out, keep their bases
    out, info = align_mode_basis_sections((a, b), [[0, 1], [2, 3]])
    assert out == (a, b) and not info
    out, info = align_mode_basis_sections((a, b), [[0, 1], [1, 2]], [True, False])
    assert out == (a, b) and not info


def test_neighbours_need_the_same_number_of_fields(box_mesh):
    from anisotropic_section_model.section_analysis import SectionAnalysis
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    solid = SolidSectionAnalysis(box_mesh)
    a = SectionAnalysis.from_solid(solid, mode_basis="solid_gbt", mode_basis_modes=2)
    b = SectionAnalysis.from_solid(solid, mode_basis="beam")
    with pytest.raises(ValueError, match="same number of fields"):
        align_mode_basis_sections((a, b), [[0, 1], [1, 2]])


def test_beam_basis_on_a_section_per_element_matches_timoshenko(tmp_path, monkeypatch, box_mesh):
    """Six plane-section fields and the warping fields the provider fixes itself: nothing to turn."""
    tim = _tip(tmp_path, monkeypatch, "tim", job.TIM, box_mesh, _rows())
    beam = _tip(tmp_path, monkeypatch, "beam", job.MB, box_mesh, _rows("beam", 0))
    np.testing.assert_allclose(beam, tim, rtol=2e-3, atol=2e-3 * np.abs(tim).max())


@pytest.mark.parametrize("basis, modes", [("solid_gbt", 2), ("spectral", 4)])
def test_richer_bases_on_a_tapered_member_follow_timoshenko(tmp_path, monkeypatch, box_mesh, basis, modes):
    """With a diaphragm at each end the section keeps its shape there, and the richer bases
    give the Timoshenko tip motion (the twist a little more: the walls distort in between).
    Without the turn between sections the shared amplitudes mean different fields on the two
    sides of a node and the twist is several times off."""
    tim = _tip(tmp_path, monkeypatch, "tim", job.TIM, box_mesh, _rows())
    rich = _tip(tmp_path, monkeypatch, basis, job.MB, box_mesh, _rows(basis, modes), diaphragms=True)
    np.testing.assert_allclose(rich[[0, 1, 2, 4, 5]], tim[[0, 1, 2, 4, 5]], rtol=6e-3, atol=6e-3 * np.abs(tim).max())
    assert 0.0 <= rich[3] / tim[3] - 1.0 < 0.05
    monkeypatch.setattr(section_job, "align_mode_basis_sections", lambda per, conn, use=None: (tuple(per), {}))
    raw = _tip(tmp_path, monkeypatch, basis + "_raw", job.MB, box_mesh, _rows(basis, modes), diaphragms=True)
    assert abs(raw[3] / tim[3] - 1.0) > 1.0


def test_the_job_records_the_alignment_and_refuses_mixed_bases(tmp_path, box_mesh):

    jd = str(tmp_path / "job")
    _write(jd, job.MB, box_mesh, _rows("solid_gbt", 2))
    conn = np.array([[e, e + 1] for e in range(job.N_EL)])
    ed = {"ids": np.arange(job.N_EL), "types": np.array([job.MB] * job.N_EL), "connectivity": conn}
    out = attach_section_analyses(jd, ed)
    info = out[MODE_BASIS_ALIGNMENT_KEY]
    assert sorted(info) == list(range(1, job.N_EL))
    assert min(i["match"] for i in info.values()) > 0.99
    assert all(info[e]["reference"] == e - 1 for e in info)
    assert len(set(out["extra_dofs"])) == 1

    with open(os.path.join(jd, "element_section.txt"), "w", encoding="utf-8") as f:
        f.write(_rows("solid_gbt", 2, n_modes={3: 4}))
    with pytest.raises(ValueError, match="one basis with one number of modes"):
        attach_section_analyses(jd, ed)
