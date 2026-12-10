"""SV-003: a nonlinear buckling job keeps its own supports and its ``[Buckling]`` keys."""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

import pytest

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from onedfem.pre_processing.parsing.simulation_settings_parser import parse_simulation_settings  # noqa: E402
from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory  # noqa: E402

SMOKE = PROJECT_ROOT / "jobs" / "job_smoke_buckling"


def _job(tmp_path: Path, extra: str) -> Path:
    job = tmp_path / "job"
    shutil.copytree(SMOKE, job)
    el = job / "element.txt"
    el.write_text(el.read_text(encoding="utf-8").replace(
        "LinearEulerBernoulliBeamElement3D", "NonlinearEulerBernoulliBeamElement3D"), encoding="utf-8")
    sim = job / "simulation_settings.txt"
    sim.write_text(sim.read_text(encoding="utf-8").rstrip() + "\nnonlinear_buckling = true\n" + extra,
                   encoding="utf-8")
    return job


def test_buckling_section_keeps_continuation_keys(tmp_path: Path) -> None:
    job = _job(tmp_path, "num_increments = 3\nload_factors = 0.2, 0.6, 1.0\ncontinuation_method = arc_length\n"
                         "arc_length_radius = 0.02\narc_length_alpha_scale = 0.5\nimperfection_source = linear_buckling\n"
                         "imperfection_mode_index = 1\nimperfection_scale = 0.001\nline_search = true\n")
    bk = parse_simulation_settings(str(job / "simulation_settings.txt"))["buckling"]
    assert bk["num_increments"] == 3
    assert bk["load_factors"] == [0.2, 0.6, 1.0]
    assert bk["continuation_method"] == "arc_length"
    assert bk["arc_length_radius"] == 0.02
    assert bk["arc_length_alpha_scale"] == 0.5
    assert bk["imperfection_source"] == "linear_buckling"
    assert bk["imperfection_mode_index"] == 1
    assert bk["imperfection_scale"] == 0.001
    assert bk["line_search"] is True


@pytest.mark.integration
def test_nonlinear_buckling_job_uses_its_supports(tmp_path: Path) -> None:
    """Clamped at the last node, loaded at the middle: the clamped node must not move."""
    job = _job(tmp_path, "num_increments = 2\n")
    pd = job / "prescribed_displacement.txt"
    pd.write_text(pd.read_text(encoding="utf-8").replace("        0          ", "        4          "),
                  encoding="utf-8")
    pl = job / "point_load.txt"
    pl.write_text(pl.read_text(encoding="utf-8").replace("    2.000000     0.000000     0.000000",
                                                         "    1.000000     0.000000     0.000000"),
                  encoding="utf-8")
    res = Path(setup_job_results_directory("pytest_nl_buckling_supports"))
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    summary = json.loads((res / "diagnostics" / "nonlinear_buckling_summary.json").read_text(encoding="utf-8"))
    assert summary["increments_requested"] == 2
    assert summary["increments_completed"] == 2
    rows = (res / "primary_results" / "nonlinear_buckling_results" / "continuation_history.csv").read_text(
        encoding="utf-8").splitlines()[1:]
    tip = [abs(float(r.split(",")[6])) for r in rows]
    assert max(tip) == 0.0


@pytest.mark.integration
def test_nonlinear_buckling_load_control_keeps_its_solution(tmp_path: Path) -> None:
    """Each increment starts from the last one, so the history shows the path, not zeros."""
    job = _job(tmp_path, "num_increments = 2\n")
    res = Path(setup_job_results_directory("pytest_nl_buckling_path"))
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    rows = (res / "primary_results" / "nonlinear_buckling_results" / "continuation_history.csv").read_text(
        encoding="utf-8").splitlines()[1:]
    tip = [float(r.split(",")[6]) for r in rows]
    assert tip[0] < 0.0
    assert tip[1] == pytest.approx(2.0 * tip[0], rel=1e-4)
