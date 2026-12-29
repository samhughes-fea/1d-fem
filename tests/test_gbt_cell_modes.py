"""Cell shear-flow modes of GBT sections with more than one cell: the ``[cell_modes]`` column.

The modes are the section provider's (contract 3.26); the job tests are skipped on an older one.

- ``element_section.txt`` takes the fifth column, and refuses a value other than 0 or 1.
- A section is built with the modes for every element on it, or for none.
- A beam with the cell mode added to its shear-free modes twists at least as far under a tip
  torque as without it, on a prismatic and on a tapered two-cell box: the beam without is the
  beam with, held. (Mode bases that mixed the two between elements made the tapered beam stiffer.)
- A load on the web between the cells drives the cell mode.
"""

from __future__ import annotations

import csv

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SECTION_API_VERSION

GBT = "LinearGBTBeamElement3D"
needs_cells = pytest.mark.skipif(tuple(SECTION_API_VERSION) < (3, 26),
                                 reason="the section provider has no cell shear-flow modes (contract 3.26)")
L, N_EL = 4.0, 8
WALLS = ((1, 1, 2), (2, 2, 3), (3, 3, 4), (4, 4, 5), (5, 5, 6), (6, 6, 1), (7, 2, 5))    # wall 7: the web


def _points(x: float, taper: bool):
    s = 1.0 - (0.4 * x / L if taper else 0.0)
    return {1: (-0.5 * s, -0.12 * s), 2: (-0.1, -0.2 * s), 3: (0.5 * s, -0.16 * s),
            4: (0.5 * s, 0.16 * s), 5: (-0.1, 0.2 * s), 6: (-0.5 * s, 0.12 * s)}


def _write(job, modes: int, cells, taper: bool, load: str) -> None:
    """A clamped two-cell aluminium box of ``N_EL`` elements; ``cells`` is the ``[cell_modes]``
    value of every element, or one per element, or ``None`` for no column."""
    job.mkdir()
    xn = np.linspace(0.0, L, N_EL + 1)

    def w(name, text):
        (job / name).write_text(text, encoding="utf-8")

    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(f"{i} {x:.12g} 0 0\n" for i, x in enumerate(xn)))
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order] [warping]\n"
      + "".join(f"{e} {e} {e + 1} {GBT} 2 2 2 2 2 2 2 0\n" for e in range(N_EL)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n" + "".join(f"{e} 7e10 2.7e10 0.3 0\n" for e in range(N_EL)))
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} 1e-3 0.0 1e-8 1e-8 1e-9 0.8333 0.0\n" for e in range(N_EL)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      + (f"{L} 0 0 0 0 0 1000.0 0 0\n" if load == "torque" else ""))
    if load == "web":
        w("wall_load.txt", "[Wall_Load]\n[element_id] [wall_id] [p_x] [p_s] [p_n]\n"
          + "".join(f"{e} 7 0.0 1000.0 0.0\n" for e in range(N_EL // 2, N_EL)))
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\nmax_iterations = 500\n")
    w("laminate.txt", "[Ply_Material]\n[material_id] [E1] [E2] [G12] [nu12] [G13] [G23] [rho]\n"
      "1 7e10 7e10 2.6923e10 0.3 2.6923e10 2.6923e10 0\n"
      "[Laminate]\n[laminate_id] [ply] [material_id] [angle_deg] [thickness]\n1 1 1 0.0 0.004\n")
    x_sec = 0.5 * (xn[:-1] + xn[1:])
    if taper:
        x_sec = np.concatenate([x_sec, xn])
    geo = ["[Section_Point]", "[section_id] [point_id] [y] [z]"]
    walls = ["[Section_Wall]", "[section_id] [wall_id] [point_start] [point_end] [laminate_id]"]
    for s, x in enumerate(x_sec):
        geo += [f"{s + 1} {p} {y:.15g} {z:.15g}" for p, (y, z) in _points(float(x), taper).items()]
        walls += [f"{s + 1} {wid} {a} {b} 1" for wid, a, b in WALLS]
    w("section_geometry.txt", "\n".join(geo + walls) + "\n")
    per_element = cells if isinstance(cells, (list, tuple)) else [cells] * N_EL
    cols = "" if cells is None else " [cell_modes]"
    w("element_section.txt", f"[Element_Section]\n[element_id] [section_id] [modes] [shear_modes]{cols}\n"
      + "".join(f"{e} {e + 1 if taper or isinstance(cells, (list, tuple)) is False else 1} {modes} 0"
                + ("" if cells is None else f" {per_element[e]}") + "\n" for e in range(N_EL)))
    if taper:
        from onedfem.pre_processing.parsing.section_taper_parser import format_section_taper_file

        shapes = {}
        for e in range(N_EL):
            ends = N_EL + 1 + e
            before, after = (e if e > 0 else ends), (e + 2 if e < N_EL - 1 else ends + 1)
            shapes[e] = ((before, ends, ends + 1, after), 0.5 * float(xn[e + 1] - xn[e]))
        w("section_taper.txt", format_section_taper_file({}, tapers_gbt=shapes))
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(["UX", "UY", "UZ", "RX", "RY", "RZ", "Q*"])))


def _solve(tmp_path, name: str, modes: int, cells, taper: bool, load: str) -> np.ndarray:
    """Nodal displacements ``(nodes, dofs per node)``."""
    from onedfem.workflow_orchestrator.run_job import process_job

    job, res = tmp_path / f"job_{name}", tmp_path / f"res_{name}"
    _write(job, modes, cells, taper, load)
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    with open(res / "primary_results" / "global" / "U_global.csv", newline="", encoding="utf-8") as f:
        U = np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return U.reshape(N_EL + 1, -1)


def test_element_section_takes_cell_modes(tmp_path):
    from onedfem.pre_processing.parsing.element_section_parser import (parse_element_section_cell_modes,
                                                                        parse_element_section_modes)

    f = tmp_path / "element_section.txt"
    f.write_text("[Element_Section]\n[element_id] [section_id] [modes] [shear_modes] [cell_modes]\n0 1 6 0 1\n1 2 4 1 0\n",
                 encoding="utf-8")
    assert parse_element_section_modes(str(f)) == {0: (1, 6, 0), 1: (2, 4, 1)}
    assert parse_element_section_cell_modes(str(f)) == {0: True, 1: False}
    f.write_text("[Element_Section]\n[element_id] [section_id] [modes] [shear_modes]\n0 1 6 0\n", encoding="utf-8")
    assert parse_element_section_cell_modes(str(f)) == {0: False}
    f.write_text("[Element_Section]\n[element_id] [section_id] [modes] [shear_modes] [cell_modes]\n0 1 6 0 2\n",
                 encoding="utf-8")
    with pytest.raises(ValueError, match="0 or 1"):
        parse_element_section_cell_modes(str(f))


@needs_cells
def test_a_section_has_the_cell_modes_for_every_element_or_none(tmp_path):
    from onedfem import load_job

    _write(tmp_path / "job_mixed", 3, [1, 0] * (N_EL // 2), False, "torque")
    with pytest.raises(ValueError, match="share a section"):
        load_job(str(tmp_path / "job_mixed"), str(tmp_path / "work"))


@needs_cells
@pytest.mark.parametrize("taper", [False, True])
def test_the_cell_mode_does_not_stiffen_the_beam(tmp_path, taper):
    plain = _solve(tmp_path, "plain", 3, None, taper, "torque")
    cells = _solve(tmp_path, "cells", 4, 1, taper, "torque")
    assert cells.shape[1] == plain.shape[1] + 2
    twist_plain, twist_cells = plain[-1, 3], cells[-1, 3]
    assert twist_plain > 0.0
    assert twist_cells >= twist_plain * (1.0 - 1e-9)
    assert twist_cells < 1.1 * twist_plain


@needs_cells
def test_a_load_on_the_web_drives_the_cell_mode(tmp_path):
    off = _solve(tmp_path, "off", 4, 0, False, "web")
    on = _solve(tmp_path, "on", 4, 1, False, "web")
    np.testing.assert_allclose(_solve(tmp_path, "none", 4, None, False, "web"), off, rtol=0, atol=0)
    p = on.shape[1] - 6 - 2 * 4               # warping amplitudes, then each mode's amplitude and slope
    a_cell = on[:, 6 + p]
    assert np.abs(a_cell).max() > 0.1 * np.abs(on[:, 6 + p::2]).max()
    # the web carries the load to the root either way; the section's own motion differs
    np.testing.assert_allclose(on[-1, 2], off[-1, 2], rtol=0.05)
    assert abs(on[-1, 3] - off[-1, 3]) > 1e-3 * abs(off[-1, 3])
