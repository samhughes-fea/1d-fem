"""SV-005 (#191): a failed Newton increment must not be written as the result.

The runner goes back to the last converged increment, writes that state and marks the
result partial in ``primary_summary.csv``, the run manifest and the log.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from onedfem.simulation_runner.static.nonlinear_static_simulation import NonlinearStaticSimulationRunner
from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory

from test_corotational_nonlinear_job_tangent_modes import _write_corotational_nl_job


def _job_with_increments(job_dir: Path, n: int) -> None:
    _write_corotational_nl_job(job_dir, tangent_mode="elastic_material")
    settings = job_dir / "simulation_settings.txt"
    text = settings.read_text(encoding="utf-8").replace("num_increments = 1", f"num_increments = {n}")
    settings.write_text(text, encoding="utf-8")


def _summary(res_dir: str) -> dict:
    with (Path(res_dir) / "primary_results" / "primary_summary.csv").open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))[-1]


def _run(tmp_path: Path, tag: str, n: int) -> str:
    job_dir = tmp_path / tag
    _job_with_increments(job_dir, n)
    res_dir = setup_job_results_directory(tag)
    process_job(str(job_dir), res_dir, {}, {}, force_serial=True, max_processes_per_job=1)
    return res_dir


def test_failed_increment_writes_last_converged_state(tmp_path, monkeypatch):
    real_solve = NonlinearStaticSimulationRunner._newton_raphson_solve
    seen: dict = {}

    def solve_failing_second(self, F_ext_global, U_global, load_factor):
        U, dU, converged = real_solve(self, F_ext_global, U_global, load_factor)
        seen["runner"] = self
        if self.load_increment_index == 1:
            seen["U_inc1"] = np.array(U, copy=True)
            return U, dU, converged
        # an unconverged iterate that differs from the converged first increment
        return U + 1.0e-2, dU, False

    monkeypatch.setattr(NonlinearStaticSimulationRunner, "_newton_raphson_solve", solve_failing_second)
    res_dir = _run(tmp_path, "test_sv005_partial", 3)

    runner = seen["runner"]
    assert runner.newton_converged is False
    assert runner.result_status == "partial"
    assert runner.load_increments_completed == 1
    assert np.isclose(runner.load_factor_reached, 1.0 / 3.0)
    np.testing.assert_allclose(runner.U_global, seen["U_inc1"], rtol=0.0, atol=0.0)

    row = _summary(res_dir)
    assert row["result_status"] == "partial"
    assert str(row["newton_converged"]).strip() in ("False", "false", "0")
    assert int(row["load_increments_completed"]) == 1
    assert int(row["load_increments_requested"]) == 3
    assert np.isclose(float(row["load_factor_reached"]), 1.0 / 3.0)
    assert np.isclose(float(row["max_abs_U_global"]), np.max(np.abs(seen["U_inc1"])), rtol=1e-5)

    manifest = json.loads((Path(res_dir) / "logs" / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["solver_status"]["result_status"] == "partial"
    assert np.isclose(manifest["solver_status"]["load_factor_reached"], 1.0 / 3.0)

    log_text = (Path(res_dir) / "logs" / "process_job.log").read_text(encoding="utf-8")
    assert "PARTIAL RESULT" in log_text


def test_converged_run_is_marked_converged(tmp_path):
    res_dir = _run(tmp_path, "test_sv005_converged", 2)
    row = _summary(res_dir)
    assert row["result_status"] == "converged"
    assert np.isclose(float(row["load_factor_reached"]), 1.0)
    assert int(row["load_increments_completed"]) == int(row["load_increments_requested"]) == 2
    manifest = json.loads((Path(res_dir) / "logs" / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["solver_status"]["result_status"] == "converged"
