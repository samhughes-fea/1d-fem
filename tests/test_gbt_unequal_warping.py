"""GBT elements whose sections have different numbers of Saint-Venant warping fields.

A circular tube has no torsional warping, so its section carries two Saint-Venant fields
(those of the shear forces); any other closed section carries three. A blade starts as a
circle and becomes an aerofoil, so both meet at a node (bug EL-002).
"""

from __future__ import annotations

import csv
import os

import numpy as np
import pytest

from onedfem.pre_processing.element_library.dof_layout import mesh_extra_dofs

GBT = "LinearGBTBeamElement3D"
E, NU, T, R = 70e9, 0.3, 0.004, 0.5
N_WALLS, MODES = 16, 2
LENGTH, N_EL = 4.0, 8


def _write(job, sections, loads=""):
    """A cantilever of ``N_EL`` GBT elements; ``sections[e]`` is 1 (the circle) or 2 (an ellipse
    0.1 % out of round), clamped at the root, with ``loads`` as the rows of ``wall_load.txt``."""
    job.mkdir()
    G = E / (2 * (1 + NU))

    def w(name, text):
        (job / name).write_text(text, encoding="utf-8")

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
      + "".join(f"{i} {LENGTH * i / N_EL:.9g} 0 0\n" for i in range(N_EL + 1)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order] [warping]\n"
      + "".join(f"{e} {e} {e + 1} {GBT} 2 2 2 2 2 2 2 0\n" for e in range(N_EL)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} 7e10 2.7e10 0.3 0\n" for e in range(N_EL)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} 1e-3 0.0 1e-8 1e-8 1e-9 0.8333 0.0\n" for e in range(N_EL)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n")
    w("simulation_settings.txt",
      "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\nmax_iterations = 500\n")
    w("laminate.txt", "[Ply_Material]\n[material_id] [E1] [E2] [G12] [nu12] [G13] [G23] [rho]\n"
      f"1 {E} {E} {G} {NU} {G} {G} 2700\n[Laminate]\n[laminate_id] [ply] [material_id] [angle_deg] [thickness]\n"
      f"1 1 1 0.0 {T}\n")
    phi = 2.0 * np.pi * np.arange(N_WALLS) / N_WALLS
    points, walls = "", ""
    for sid, (a, b) in ((1, (R, R)), (2, (1.001 * R, 0.999 * R))):
        points += "".join(f"{sid} {k + 1} {a * np.cos(p):.15g} {b * np.sin(p):.15g}\n" for k, p in enumerate(phi))
        walls += "".join(f"{sid} {k + 1} {k + 1} {(k + 1) % N_WALLS + 1} 1\n" for k in range(N_WALLS))
    w("section_geometry.txt", "[Section_Point]\n[section_id] [point_id] [y] [z]\n" + points
      + "[Section_Wall]\n[section_id] [wall_id] [point_start] [point_end] [laminate_id]\n" + walls)
    w("element_section.txt", "[Element_Section]\n[element_id] [section_id] [modes] [shear_modes]\n"
      + "".join(f"{e} {s} {MODES} 0\n" for e, s in enumerate(sections)))
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ", "Q*"))))
    if loads:
        w("wall_load.txt", "[Wall_Load]\n[element_id] [wall_id] [p_x] [p_s] [p_n]\n" + loads)


def _attached(job):
    from onedfem.pre_processing.section_job import attach_section_analyses

    ed = {"ids": np.arange(N_EL), "types": np.array([GBT] * N_EL),
          "connectivity": np.array([[e, e + 1] for e in range(N_EL)])}
    return attach_section_analyses(str(job), ed)


def test_a_circle_beside_an_ellipse_gets_its_missing_field(tmp_path):
    """The circle's section is padded with a third warping field that displaces nothing, so every
    element has the same unknowns in the same places, and its elements are told to hold it."""
    from onedfem.pre_processing.section_job import GBT_NULL_WARPING_KEY

    _write(tmp_path / "job", [1] * 4 + [2] * 4)
    out = _attached(tmp_path / "job")
    sections = out["section_analysis_per_element"]
    assert [s.gbt_sv_modes for s in sections] == [3] * N_EL
    held = out[GBT_NULL_WARPING_KEY]
    assert all(np.array_equal(v, [[0.0], [0.0], [1.0]]) for v in held[:4]) and held[4:] == (None,) * 4
    assert out["extra_dofs"].tolist() == [3 + 2 * MODES] * N_EL and mesh_extra_dofs(out) == 3 + 2 * MODES
    K, M = sections[0].gbt_stiffness, sections[0].gbt_mass
    assert K.shape == sections[-1].gbt_stiffness.shape and M.shape == sections[-1].gbt_mass.shape
    for row in (6 + 2, 6 + 3 + 2):                        # the padded field's b' and b
        assert not K[row].any()
    assert not M[6 + 2].any() and not sections[0].gbt_moments[6 + 2].any()


def test_a_turned_circle_holds_the_turned_amplitude(tmp_path):
    """After an ellipse the circle's fields are turned to the ellipse's, and the amplitude held is
    the padded field's in the turned fields: the column of the turn at its place."""
    from onedfem.pre_processing import section_job as sj

    _write(tmp_path / "job", [2] * 4 + [1] * 4)
    seen = {}
    original = sj.align_gbt_sections

    def spy(*args, **kwargs):
        sections, info = original(*args, **kwargs)
        seen.update(info)
        return sections, info

    sj.align_gbt_sections = spy
    try:
        out = _attached(tmp_path / "job")
    finally:
        sj.align_gbt_sections = original
    held = out[sj.GBT_NULL_WARPING_KEY]
    assert held[:4] == (None,) * 4
    column = seen[4]["Rw"][:, 2]
    assert np.allclose(held[4][:, 0], column / np.linalg.norm(column), atol=1e-14)
    assert all(np.array_equal(v, held[4]) for v in held[5:])


def test_pad_gbt_warping_keeps_the_section(tmp_path):
    """Without the padded rows the matrices are the section's own, and a section that has every
    field is returned as it is."""
    from onedfem.pre_processing.section_job import pad_gbt_warping

    _write(tmp_path / "job", [1] * N_EL)
    circle = _attached(tmp_path / "job")["section_analysis_per_element"][0]
    assert circle.gbt_sv_modes == 2 and pad_gbt_warping(circle, 2) is circle
    padded = pad_gbt_warping(circle, 3)
    keep = np.delete(np.arange(padded.gbt_stiffness.shape[0]), [8, 11])
    assert np.array_equal(padded.gbt_stiffness[np.ix_(keep, keep)], circle.gbt_stiffness)
    keep = np.delete(np.arange(padded.gbt_mass.shape[0]), [8])
    assert np.array_equal(padded.gbt_mass[np.ix_(keep, keep)], circle.gbt_mass)
    K, M = padded.gbt_matrices(MODES)
    assert K.shape == (6 + 2 * 3 + 3 * MODES,) * 2 and M.shape == (6 + 3 + 2 * MODES,) * 2
    with pytest.raises(ValueError, match="more than"):
        pad_gbt_warping(circle, 1)


def test_equal_counts_are_left_alone(tmp_path):
    from onedfem.pre_processing.section_job import GBT_NULL_WARPING_KEY

    _write(tmp_path / "job", [2] * N_EL)
    assert GBT_NULL_WARPING_KEY not in _attached(tmp_path / "job")


def test_the_modes_are_turned_across_a_change_of_count(tmp_path):
    """The first ellipse is aligned to the last circle, where the walk used to leave the section
    as it was built because the two had different numbers of fields."""
    from onedfem.pre_processing import section_job as sj

    _write(tmp_path / "job", [1] * 4 + [2] * 4)
    seen = {}
    original = sj.align_gbt_sections

    def spy(*args, **kwargs):
        sections, info = original(*args, **kwargs)
        seen.update(info)
        return sections, info

    sj.align_gbt_sections = spy
    try:
        _attached(tmp_path / "job")
    finally:
        sj.align_gbt_sections = original
    assert 4 in seen and seen[4]["reference"] == 3
    assert seen[4]["Rw"].shape == (3, 3) and seen[4]["Rm"].shape == (MODES, MODES)


def _solve(tmp_path, name, sections):
    """Nodal displacements and forces (one row per node) under a pinch of the last two elements."""
    from onedfem.workflow_orchestrator.run_job import process_job

    job = tmp_path / name
    opposite = N_WALLS // 2 + 1
    _write(job, sections, "".join(f"{e} {wall} 0.0 0.0 -1000.0\n" for e in (N_EL - 2, N_EL - 1) for wall in (1, opposite)))
    res = str(tmp_path / f"results_{name}")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        os.makedirs(os.path.join(res, sub))
    process_job(str(job), res, {}, {}, force_serial=True, max_processes_per_job=1)

    def read(file):
        with open(os.path.join(res, "primary_results", "global", file), newline="", encoding="utf-8") as f:
            return np.array([float(r[1]) for r in list(csv.reader(f))[1:]]).reshape(N_EL + 1, -1)

    return read("U_global.csv"), read("F_global.csv")


def _work(tmp_path, name, sections):
    """Work of the pinch on the displacements it causes."""
    U, F = _solve(tmp_path, name, sections)
    return float(np.sum(F * U))


@pytest.mark.parametrize("name, sections", [("circle_first", [1] * 4 + [2] * 4), ("ellipse_first", [2] + [1] * 7)])
def test_a_pinched_tube_part_round_is_the_round_tube(tmp_path, name, sections):
    """An ellipse 0.1 % out of round is the circle to the eye, so a tube that is round for part of
    its length takes up the work of the round tube. With the unknowns of the two parts joined
    slot by slot, mode amplitudes tied to warping amplitudes and slopes, the job did not run."""
    round_tube = _work(tmp_path, "round", [1] * N_EL)
    assert _work(tmp_path, name, sections) == pytest.approx(round_tube, rel=0.025)


def test_the_padded_field_stays_at_zero(tmp_path):
    """The amplitude of the field the circle does not have is zero at every node of a circle. Held
    through the section's stiffness alone it alternated from node to node, which the element's
    mean of the amplitude does not see, and the tube took up 3 % more work."""
    U, _ = _solve(tmp_path, "ellipse_first", [2] + [1] * 7)
    held = U[1:, 6]                                       # the ellipse's torsional warping field
    assert np.abs(held).max() < 1e-9 * np.abs(U).max()
