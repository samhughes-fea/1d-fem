"""Running job directories from the command line, and the record of each run.

The modules load on first use, because ``run_job`` is itself run as
``python -m onedfem.workflow_orchestrator.run_job``.
"""

from importlib import import_module as _import_module
from typing import TYPE_CHECKING as _TYPE_CHECKING
from typing import Any as _Any

if _TYPE_CHECKING:
    from .job_model import BuiltJob, JobBuildError, JobModel, load_job
    from .run_job import process_job, setup_job_results_directory
    from .run_manifest import write_run_manifest

# Inner names, for this repository's other directories (docs/d/D4_testing.md, section 12).
__all__ = ["BuiltJob", "JobBuildError", "JobModel", "load_job", "process_job", "setup_job_results_directory",
           "write_run_manifest"]

_HOMES = {**dict.fromkeys(("BuiltJob", "JobBuildError", "JobModel", "load_job"), "job_model"),
          "process_job": "run_job", "setup_job_results_directory": "run_job", "write_run_manifest": "run_manifest"}


def __getattr__(name: str) -> _Any:
    if name in _HOMES:
        return getattr(_import_module(f"{__name__}.{_HOMES[name]}"), name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
