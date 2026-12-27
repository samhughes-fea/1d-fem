"""1d-fem: beam finite elements for thin-walled and composite sections.

The names below are the package's public API, with those of :mod:`onedfem.sections`:

- run a job directory: ``process_job``, ``setup_job_results_directory`` and the runners;
- read a job directory into the runners' inputs, to run a runner yourself: ``load_job``, which
  gives a ``JobModel``, whose ``build`` gives a ``BuiltJob`` (``JobBuildError`` when an element
  cannot be built);
- a blade to a job and back: ``blade_beam_job``, ``blade_to_job``, ``job_to_blade``, ``b_to_job``;
- a blade cut to a section: ``thin_walled_from_cut``, ``write_section_mesh_2d``, both the section
  provider's;
- results a caller reads: ``deflection_profile``, ``extreme_fibre_profile``, ``buckling_result``
  and ``blade_vibration_modes``, each with the class it returns;
- ``ElementFactory``: the element types by name.

Each is loaded when it is first used, so ``import onedfem`` stays quick.
"""

from importlib import import_module as _import_module
from typing import TYPE_CHECKING as _TYPE_CHECKING
from typing import Any as _Any

if _TYPE_CHECKING:
    from .interfaces.blade.blade_beam_job import b_to_job, blade_beam_job, blade_to_job, job_to_blade
    from .interfaces.blade.solid_sections import write_section_mesh_2d
    from .interfaces.blade.thin_walled_sections import thin_walled_from_cut
    from .post_processing.limit_states import (
        BladeVibrationModes,
        BucklingResult,
        DeflectionProfile,
        ExtremeFibreProfile,
        blade_vibration_modes,
        buckling_result,
        deflection_profile,
        extreme_fibre_profile,
    )
    from .pre_processing.element_library import ElementFactory
    from .simulation_runner.buckling import LinearBucklingSimulationRunner
    from .simulation_runner.eigen import EigenSimulationRunner
    from .simulation_runner.static import LinearStaticSimulationRunner
    from .workflow_orchestrator import BuiltJob, JobBuildError, JobModel, load_job
    from .workflow_orchestrator.run_job import process_job, setup_job_results_directory

__version__ = "0.7.0"

__all__ = [
    "BladeVibrationModes", "BucklingResult", "BuiltJob", "DeflectionProfile", "EigenSimulationRunner",
    "ElementFactory", "ExtremeFibreProfile", "JobBuildError", "JobModel", "LinearBucklingSimulationRunner",
    "LinearStaticSimulationRunner", "__version__", "b_to_job", "blade_beam_job", "blade_to_job",
    "blade_vibration_modes", "buckling_result", "deflection_profile", "extreme_fibre_profile",
    "job_to_blade", "load_job", "process_job", "setup_job_results_directory", "thin_walled_from_cut",
    "write_section_mesh_2d",
]

#: public name -> the module that has it
_HOMES = {
    **dict.fromkeys(("b_to_job", "blade_beam_job", "blade_to_job", "job_to_blade"),
                    "onedfem.interfaces.blade.blade_beam_job"),
    **dict.fromkeys(("BladeVibrationModes", "BucklingResult", "DeflectionProfile", "ExtremeFibreProfile",
                     "blade_vibration_modes", "buckling_result", "deflection_profile",
                     "extreme_fibre_profile"), "onedfem.post_processing.limit_states"),
    "thin_walled_from_cut": "onedfem.interfaces.blade.thin_walled_sections",
    "write_section_mesh_2d": "onedfem.interfaces.blade.solid_sections",
    "ElementFactory": "onedfem.pre_processing.element_library",
    "LinearBucklingSimulationRunner": "onedfem.simulation_runner.buckling",
    "EigenSimulationRunner": "onedfem.simulation_runner.eigen",
    "LinearStaticSimulationRunner": "onedfem.simulation_runner.static",
    **dict.fromkeys(("process_job", "setup_job_results_directory"), "onedfem.workflow_orchestrator.run_job"),
    **dict.fromkeys(("BuiltJob", "JobBuildError", "JobModel", "load_job"), "onedfem.workflow_orchestrator"),
}


def __getattr__(name: str) -> _Any:
    if name in _HOMES:
        value = getattr(_import_module(_HOMES[name]), name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted({*globals(), *__all__})
