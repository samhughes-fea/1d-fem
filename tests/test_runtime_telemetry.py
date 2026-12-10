"""Runtime telemetry must not slow the solvers down (SV-001)."""

import time

from onedfem.processing.static.diagnostics.runtime_monitor_telemetry import RuntimeMonitorTelemetry


def test_snapshot_does_not_block(tmp_path):
    monitor = RuntimeMonitorTelemetry(job_results_dir=tmp_path / "primary_results")
    start = time.perf_counter()
    for _ in range(5):
        with monitor.stage("Probe"):
            pass
    per_snapshot = (time.perf_counter() - start) / 10
    assert per_snapshot < 0.05, f"a telemetry snapshot took {per_snapshot:.3f} s"


def test_stage_rows_are_written(tmp_path):
    monitor = RuntimeMonitorTelemetry(job_results_dir=tmp_path / "primary_results")
    with monitor.stage("Probe"):
        pass
    text = monitor.path.read_text(encoding="utf-8")
    assert "Probe BEGIN" in text and "Probe END" in text
