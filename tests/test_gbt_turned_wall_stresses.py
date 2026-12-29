"""Wall stresses of GBT beams do not depend on how each section's own fields came out (PP-005).

Neighbouring GBT elements share the amplitudes of their sections' warping fields and modes, so
the job turns each section's fields to continue its neighbour's. The stresses need the amplitudes
of the section's own fields. The beam here is uniform, with its one cross-section written twice,
the second time with the points in the opposite order, which gives the two sections modes of
different signs. Whichever of the two each element names, it is the same beam.
"""

from __future__ import annotations

import csv

import numpy as np
import pytest

L, N_EL, MODES = 1.2, 8, 2
HY, HZ = 0.1, 0.05
CORNERS = [(-HY, -HZ), (HY, -HZ), (HY, HZ), (-HY, HZ)]
ORDER = {1: (3, 0, 1, 2), 2: (2, 1, 0, 3)}
#: round-off of the solve, amplified where a channel's stresses nearly cancel (measured: 1.4e-13)
RTOL = 1e-9


def _write(job, element, sections, closed):
    job.mkdir(parents=True)

    def w(name, text):
        (job / name).write_text(text, encoding="utf-8")

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
      + "".join(f"{i} {L * i / N_EL:.9g} 0 0\n" for i in range(N_EL + 1)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order] [warping]\n"
      + "".join(f"{e} {e} {e + 1} {element} 2 2 2 2 2 2 2 0\n" for e in range(N_EL)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} 7e10 2.7e10 0.3 0\n" for e in range(N_EL)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} 1e-3 0.0 1e-8 1e-8 1e-9 0.8333 0.0\n" for e in range(N_EL)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      f"{L} 0 0 0 100 200 50 0 0\n")
    w("simulation_settings.txt",
      "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\nmax_iterations = 500\n")
    w("laminate.txt", "[Ply_Material]\n[material_id] [E1] [E2] [G12] [nu12] [G13] [G23] [rho]\n"
      "1 7e10 7e10 2.692e10 0.3 2.692e10 2.692e10 2700\n"
      "[Laminate]\n[laminate_id] [ply] [material_id] [angle_deg] [thickness]\n1 1 1 0.0 0.003\n")
    points, walls = "", ""
    for sid, order in ORDER.items():
        points += "".join(f"{sid} {k + 1} {CORNERS[i][0]} {CORNERS[i][1]}\n" for k, i in enumerate(order))
        walls += "".join(f"{sid} {k + 1} {k + 1} {(k + 1) % 4 + 1} 1\n" for k in range(4 if closed else 3))
    w("section_geometry.txt", "[Section_Point]\n[section_id] [point_id] [y] [z]\n" + points
      + "[Section_Wall]\n[section_id] [wall_id] [point_start] [point_end] [laminate_id]\n" + walls)
    w("element_section.txt", "[Element_Section]\n[element_id] [section_id] [modes] [shear_modes]\n"
      + "".join(f"{e} {s} {MODES} 0\n" for e, s in enumerate(sections)))
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ", "Q*"))))
    w("stress_stations.txt", "[Stress_Station]\n[x]\n0.0750001\n0.2250001\n0.6750001\n")
    return job


def _run(tmp_path, name, sections, closed):
    """``(U, {(x, y, z): [sigma_xx, |tau|]})``: means through the wall inside the walls (a corner
    belongs to two of them, and the shear's sign follows the wall's direction)."""
    from onedfem.workflow_orchestrator.run_job import process_job

    job = _write(tmp_path / name, "LinearGBTBeamElement3D", sections, closed)
    res = tmp_path / f"{name}_results"
    for d in ("primary_results", "secondary_results", "tertiary_results", "diagnostics", "logs"):
        (res / d).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    U = np.loadtxt(next(res.rglob("U_global.csv")), delimiter=",", skiprows=1)[:, 1]
    points: dict = {}
    with open(next(res.rglob("wall_stresses.csv")), newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            y, z = float(r["y"]), float(r["z"])
            if abs(abs(y) - HY) < 1e-9 and abs(abs(z) - HZ) < 1e-9:
                continue
            points.setdefault((r["x"], round(y, 9) + 0.0, round(z, 9) + 0.0), []).append(float(r["sigma_xx"]))
    return U, {k: float(np.mean(v)) for k, v in points.items()}


@pytest.mark.parametrize("closed", [True, False], ids=["box", "channel"])
def test_stresses_do_not_depend_on_the_order_a_section_is_written_in(tmp_path, closed):
    from onedfem.pre_processing.section_job import GBT_TURN_KEY, attach_section_analyses

    U, one = _run(tmp_path, "one", [1] * N_EL, closed)
    V, mixed = _run(tmp_path, "mixed", [1, 2] * (N_EL // 2), closed)
    ids = np.arange(N_EL)
    out = attach_section_analyses(str(tmp_path / "mixed"), {
        "ids": ids, "types": np.array(["LinearGBTBeamElement3D"] * N_EL),
        "connectivity": np.column_stack([ids, ids + 1])})
    # the case is only a test if a section's fields really were turned
    assert any(t is not None and max(np.abs(R - np.eye(len(R))).max() for R in t) > 1.0 for t in out[GBT_TURN_KEY])
    stride = len(U) // (N_EL + 1)
    np.testing.assert_allclose(V[-stride:][:6], U[-stride:][:6], rtol=0, atol=RTOL * np.abs(U).max())
    assert set(one) == set(mixed) and len(one) == 3 * 3 * (4 if closed else 3)
    a, b = (np.array([d[k] for k in sorted(one)]) for d in (one, mixed))
    np.testing.assert_allclose(b, a, rtol=0, atol=RTOL * np.abs(a).max())


def test_mode_basis_stresses_follow_the_turned_basis():
    """The mode-basis elements hold the turned fields themselves, so their stresses need no turn."""
    pytest.importorskip("anisotropic_section_model.mode_basis_alignment")
    from anisotropic_section_model.section_analysis import SectionAnalysis
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
    from tests.test_gbt_2d_sections import box_mesh

    solid = SolidSectionAnalysis(box_mesh())
    mb = SectionAnalysis.from_solid(solid, mode_basis="solid_gbt", mode_basis_modes=2).mode_basis
    k = mb.n - 6
    R = np.linalg.qr(np.random.default_rng(1).normal(size=(k, k)))[0]
    T = np.eye(mb.n)
    T[6:, 6:] = R
    q = np.random.default_rng(2).normal(size=2 * mb.n) * 1e-4
    own = solid.point_stresses(mode_basis=mb, modes=q)
    turned = solid.point_stresses(mode_basis=mb.rotated(R), modes=np.concatenate([T @ q[:mb.n], T @ q[mb.n:]]))
    a, b = (np.array([p.stress for p in pts])
            for pts in (own, turned))
    np.testing.assert_allclose(b, a, rtol=0, atol=1e-9 * np.abs(a).max())
