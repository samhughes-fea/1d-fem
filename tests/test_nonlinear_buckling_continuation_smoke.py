from __future__ import annotations

import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory
from onedfem.processing.common.nonlinear_buckling_continuation import (
    ImperfectionConfig,
    seed_initial_imperfection,
)
from onedfem.simulation_runner.buckling.nonlinear_buckling_simulation import NonlinearBucklingSimulationRunner


@pytest.mark.integration
def test_nonlinear_buckling_continuation_smoke_outputs_history(tmp_path: Path) -> None:
    src = PROJECT_ROOT / "jobs" / "job_smoke_buckling"
    job_copy = tmp_path / "job_nl_buckling_smoke"
    shutil.copytree(src, job_copy)

    element = job_copy / "element.txt"
    element.write_text(
        element.read_text(encoding="utf-8").replace(
            "LinearEulerBernoulliBeamElement3D",
            "NonlinearEulerBernoulliBeamElement3D",
        ),
        encoding="utf-8",
    )

    sim = job_copy / "simulation_settings.txt"
    sim.write_text(
        sim.read_text(encoding="utf-8").rstrip()
        + "\nnonlinear_buckling = true\nnum_increments = 2\n",
        encoding="utf-8",
    )

    res_dir = setup_job_results_directory("pytest_nl_buckling_continuation_smoke")
    process_job(
        str(job_copy),
        res_dir,
        {},
        {},
        force_serial=True,
        max_processes_per_job=1,
    )

    history = Path(res_dir) / "primary_results" / "nonlinear_buckling_results" / "continuation_history.csv"
    text = history.read_text(encoding="utf-8")
    assert "increment_index" in text
    assert "load_factor" in text


def test_nonlinear_buckling_imperfection_seed_from_linear_mode_shape(tmp_path: Path) -> None:
    jrd = tmp_path / "job_out"
    modal_dir = jrd / "primary_results" / "modal_results"
    modal_dir.mkdir(parents=True)
    (modal_dir / "seed_job_buckling_mode_shapes.txt").write_text("0.0\n0.2\n0.4\n", encoding="utf-8")

    runner = NonlinearBucklingSimulationRunner(
        {
            "job_results_dir": str(jrd),
            "simulation_settings": {
                "buckling": {
                    "imperfection_source": "linear_buckling",
                    "imperfection_mode_index": 0,
                    "imperfection_scale": 0.5,
                }
            },
        },
        "seed_job",
    )
    seeded, meta = seed_initial_imperfection(
        job_name="seed_job",
        primary_results_dir=str(jrd / "primary_results"),
        job_results_dir=str(jrd),
        U_global=np.zeros(3, dtype=float),
        config=ImperfectionConfig(source="linear_buckling", mode_index=0, scale=0.5),
    )
    assert np.allclose(seeded, np.array([0.0, 0.1, 0.2]))
    assert meta is not None
    assert meta["mode_index"] == 0


@pytest.mark.integration
def test_imperfect_column_benchmark_job_writes_acceptance_artifacts(tmp_path: Path) -> None:
    src = PROJECT_ROOT / "jobs" / "job_benchmark_nl_buckling_imperfect_column"
    job_copy = tmp_path / "job_benchmark_nl_buckling_imperfect_column"
    shutil.copytree(src, job_copy)

    res_dir = setup_job_results_directory("pytest_nl_buckling_imperfect_column_benchmark")
    # The imperfection is read from the job's results (a linear buckling run's mode shapes).
    modal_dir = Path(res_dir) / "primary_results" / "modal_results"
    modal_dir.mkdir(parents=True, exist_ok=True)
    (modal_dir / "job_benchmark_nl_buckling_imperfect_column_buckling_mode_shapes.txt").write_text(
        "0.0\n1.0\n0.0\n0.0\n0.0\n0.0\n0.0\n0.5\n0.0\n0.0\n0.0\n0.0\n0.0\n0.25\n0.0\n0.0\n0.0\n0.0\n0.0\n0.125\n0.0\n0.0\n0.0\n0.0\n0.0\n0.0625\n0.0\n0.0\n0.0\n0.0\n",
        encoding="utf-8",
    )

    sim = job_copy / "simulation_settings.txt"
    sim.write_text(
        sim.read_text(encoding="utf-8").rstrip()
        + "\ncontinuation_method = arc_length\n",
        encoding="utf-8",
    )

    process_job(
        str(job_copy),
        res_dir,
        {},
        {},
        force_serial=True,
        max_processes_per_job=1,
    )

    history = Path(res_dir) / "primary_results" / "nonlinear_buckling_results" / "continuation_history.csv"
    summary = Path(res_dir) / "diagnostics" / "nonlinear_buckling_summary.json"
    assert history.is_file()
    assert summary.is_file()
    htxt = history.read_text(encoding="utf-8")
    stxt = summary.read_text(encoding="utf-8")
    assert ",load_control," in htxt or ",arc_length," in htxt
    assert "history_csv" in stxt
    rows = htxt.strip().splitlines()
    assert len(rows) >= 2
    lam = [float(r.split(",")[1]) for r in rows[1:]]
    assert all(r.split(",")[2] == "1" for r in rows[1:])
    assert lam[-1] >= 1.0 > lam[-2]
