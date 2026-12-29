"""The warning for corotational beams that are too long for how much they bend (bug EL-013).

A straight cantilever of length over radius of gyration 30 is rolled by a tip moment to 1 rad. The exact
answer is a circle, whose tip turns by ``M L / (E I)`` (equations). The measure of an element is its
bending rotation times its length over the radius of gyration: 1.9 with 4 elements, 0.47 with 8.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pytest

import test_arc_length as arc
from onedfem.pre_processing.element_library.element_factory import ElementFactory

L, SLENDER, E, A = 1.0, 30.0, 1.0e7, 1.0e-2
STATIC = ("[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-9\nrelative_tolerance = 1e-9\n"
          "relative_reference = first_residual\nmax_iterations = 60\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
          "[Nonlinear]\nnum_increments = 4\nline_search = false\n")


def _roll(root: Path, n: int, element: str, settings: str = STATIC) -> Path:
    from onedfem.workflow_orchestrator.run_job import process_job

    inertia = A * (L / SLENDER) ** 2
    x = np.linspace(0.0, L, n + 1)
    held = [(0, d) for d in ("UX", "UY", "UZ", "RX", "RY", "RZ")]
    job, res = root / "job", root / "results"
    arc._frame_job(job, np.column_stack([x, 0 * x]), E, A, inertia, held, n, 1.0, 1.0, 1)
    text = (job / "element.txt").read_text(encoding="utf-8")
    (job / "element.txt").write_text(text.replace("CorotationalEulerBernoulliBeamElement3D", element), encoding="utf-8")
    (job / "point_load.txt").write_text("[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
                                        f"{L} 0 0 0 0 0 0 {-E * inertia / L:.15g} 0\n", encoding="utf-8")
    if settings:
        (job / "simulation_settings.txt").write_text(settings, encoding="utf-8")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    return res


@pytest.fixture
def warned():
    """The check's warnings. On its own logger: a job replaces the root handlers, and with them caplog's."""
    messages: list = []
    handler = logging.Handler(logging.WARNING)
    handler.emit = lambda record: messages.append(record.getMessage())
    log = logging.getLogger("onedfem.processing.common.bending_mesh_check")
    log.addHandler(handler)
    yield messages
    log.removeHandler(handler)


def _tip_rotation(res: Path, n: int) -> float:
    U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1)[:, 1]
    return float(-U.reshape(n + 1, -1)[-1, 4])


@pytest.mark.parametrize("element", ["CorotationalEulerBernoulliBeamElement3D", "CorotationalTimoshenkoBeamElement3D"])
def test_a_coarse_mesh_warns_and_a_fine_one_does_not(tmp_path, warned, element):
    """The warned mesh is 1.6 % off. The quiet one is within 0.2 %, twice the 0.1 % it has."""
    coarse = _tip_rotation(_roll(tmp_path / "4", 4, element), 4)
    assert len(warned) == 1 and "EL-013" in warned[0] and "about 2 times as many" in warned[0]
    fine = _tip_rotation(_roll(tmp_path / "8", 8, element), 8)
    assert len(warned) == 1                                               # nothing new
    assert abs(coarse - 1.0) > 0.01
    assert fine == pytest.approx(1.0, abs=2e-3)


def test_nonlinear_buckling_warns(tmp_path, warned):
    _roll(tmp_path, 4, "CorotationalEulerBernoulliBeamElement3D",
          STATIC.replace("static_nonlinear", "buckling").replace(
              "[Nonlinear]\nnum_increments = 4\nline_search = false\n",
              "[Buckling]\nenabled = true\nnonlinear_buckling = true\nnum_increments = 4\n"))
    assert len(warned) == 1


def test_a_nonlinear_transient_warns(tmp_path, warned):
    """The same moment put on suddenly: the first swing bends the 4 elements more than the static answer."""
    _roll(tmp_path, 4, "CorotationalEulerBernoulliBeamElement3D", STATIC.replace("static_nonlinear", "transient").replace(
        "[Nonlinear]\nnum_increments = 4\nline_search = false\n",
        "[Transient]\nenabled = true\nnonlinear = true\nt_end = 0.05\ndt = 0.0025\n"))
    assert len(warned) == 1


def test_every_section_based_corotational_beam_has_the_measure():
    names = [n for n in ElementFactory.NONLINEAR_ELEMENT_CLASS_MAP
             if n.startswith("Corotational") and n != "CorotationalBeamElement3D"]
    assert len(names) == 7
    assert all(callable(ElementFactory.capability(n, "bending_mesh_measure", None)) for n in names)
