# onedfem/workflow_orchestrator/job_model.py
"""A job directory read into the inputs the runners take, for callers that drive a runner themselves.

``process_job`` reads a job directory, builds its elements and runs the solver the settings
name. A caller that runs a runner itself (several load cases on one beam, or a runner's
results read in memory) needs the same inputs without the run. ``load_job`` reads them, the
same way ``process_job`` does (it calls ``load_job``), and ``JobModel.build`` builds the
elements and their stiffness, force and (on request) mass objects::

    model = load_job("jobs/job_0001", "work/job_0001")
    built = model.build(mass=True)
    runner = LinearStaticSimulationRunner(**built.static_runner_inputs(job_name="case_1"))
    runner.prescribed_displacements = model.prescribed_displacements

    for name, q in load_cases.items():               # same beam, other loads
        case = built.with_loads(distributed_loads=q, work_dir=f"work/{name}")

``with_loads`` reuses the stiffness and mass objects and computes only the force objects
again, which is right only where the stiffness does not depend on the load: it refuses a job
whose settings make it depend (nonlinear static, nonlinear or prestressed buckling, P-delta,
nonlinear transient).

Public API
----------
load_job, JobModel, BuiltJob, JobBuildError.
"""

from __future__ import annotations

import logging
import os
from dataclasses import dataclass, replace
from typing import Any, Dict, Optional

import numpy as np
import numpy.typing as npt

from onedfem.pre_processing.element_library import ElementFactory
from onedfem.pre_processing.element_library.dof_layout import mesh_dof_per_node
from onedfem.pre_processing.element_library.parallel_compute import (
    compute_element_force_parallel,
    compute_element_mass_parallel,
    compute_element_mass_sequential,
    compute_element_stiffness_parallel,
)
from onedfem.pre_processing.mode_basis_supports import HOLDS_KEY, merge_holds, mesh_warnings
from onedfem.pre_processing.parsing import (
    ElementParser,
    GridParser,
    MaterialParser,
    SectionParser,
    effective_buckling_config,
    effective_transient_config,
    parse_distributed_load,
    parse_point_load,
    parse_precurvature,
    parse_prescribed_displacement,
    parse_simulation_settings,
)
from onedfem.pre_processing.section_job import attach_section_analyses
from onedfem.pre_processing.thermal_loads import THERMAL_KEY
from onedfem.processing.static.follower_loads import FOLLOWER_LOAD_FILE, parse_follower_load

__all__ = ["BuiltJob", "JobBuildError", "JobModel", "load_job"]

log = logging.getLogger(__name__)

#: the folders under a work directory that element builds and the runners write to
_WORK_FOLDERS = ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics")


class JobBuildError(RuntimeError):
    """An element, or its stiffness, force or mass object, could not be built."""


def _needs_geometric_stiffness(simulation_settings: Dict[str, Any]) -> bool:
    """Whether the job assembles geometric stiffness: buckling, or a P-delta static solve."""
    solver_type = str(simulation_settings.get("type", "")).lower()
    second_order = str((simulation_settings.get("static") or {}).get("second_order", "none")).lower()
    return solver_type == "buckling" or (solver_type == "static" and second_order != "none")


def _check_thermal_job(element_dictionary: Dict[str, Any], simulation_settings: Dict[str, Any]) -> None:
    """Refuse ``thermal_load.txt`` in a job that would not apply it as a static load."""
    loads = element_dictionary.get(THERMAL_KEY)
    if loads is None:
        return
    solver_type = str(simulation_settings.get("type", "")).lower()
    if solver_type not in ("static", "buckling"):
        raise ValueError(f"thermal_load.txt is a static load: it works in static and buckling jobs, not in "
                         f"'{solver_type}' ones")
    newton = solver_type == "static" and simulation_settings.get("_resolved_static_kind", "linear") == "nonlinear"
    loaded = {str(t) for t, x in zip(element_dictionary["types"], loads) if x is not None}
    turning = sorted(t for t in loaded if t.startswith("Corotational"))
    if turning and not newton:
        raise ValueError(f"thermal loads on {', '.join(turning)} turn with the element, so they need a nonlinear "
                         "static job; use the linear element type in linear static and buckling jobs")


def _stiffness_follows_load(simulation_settings: Dict[str, Any]) -> Optional[str]:
    """Why the job's stiffness depends on its load, or None when it does not."""
    solver_type = str(simulation_settings.get("type", "")).lower()
    if solver_type == "static" and simulation_settings.get("_resolved_static_kind", "linear") == "nonlinear":
        return "a nonlinear static job forms its tangent stiffness from the load"
    if str((simulation_settings.get("static") or {}).get("second_order", "none")).lower() != "none":
        return "a P-delta (second_order) job adds the geometric stiffness of the load"
    if solver_type == "buckling":
        bk = effective_buckling_config(simulation_settings)
        if bk["nonlinear_buckling"] or bk["buckling_prestress"] != "linear_static":
            return "a nonlinear or nonlinearly prestressed buckling job forms its stiffness from the load"
    if solver_type in ("transient", "dynamic"):
        tr = effective_transient_config(simulation_settings)
        if bool(tr.get("nonlinear", False)) or str(tr.get("scheme") or "newmark").strip().lower() == "hht":
            return "a nonlinear transient job forms its tangent stiffness from the load"
    return None


def _make_work_folders(work_dir: str) -> str:
    """Create ``work_dir`` and the folders under it that builds and runners write to; return its path."""
    work_dir = os.path.abspath(work_dir)
    for sub in _WORK_FOLDERS:
        os.makedirs(os.path.join(work_dir, sub), exist_ok=True)
    return work_dir


def _loads(value: Optional[npt.ArrayLike], default: np.ndarray) -> np.ndarray:
    """``None``: the job's own loads; an array (empty for none): that one."""
    return default if value is None else np.asarray(value, dtype=float)


def _object_array(items) -> np.ndarray:
    out = np.empty(len(items), dtype=object)
    for i, item in enumerate(items):
        out[i] = item
    return out


def _compute(elements: np.ndarray, what: str, parallel: bool, num_processes: Optional[int]) -> np.ndarray:
    """Each element's stiffness (``"stiffness"``), force or mass object, as ``process_job`` computes them."""
    sequential = {
        "stiffness": lambda e: e.element_stiffness_matrix() if e is not None else None,
        "force": lambda e: e.element_force_vector() if e is not None else None,
    }
    if what == "mass":
        if parallel:
            try:
                return compute_element_mass_parallel(list(elements), num_processes=num_processes)
            except Exception as exc:  # the parallel pool failed: compute in this process instead
                log.warning("Parallel mass computation failed: %s, falling back to sequential", exc)
        return compute_element_mass_sequential(list(elements))
    if parallel:
        parallel_fn = compute_element_stiffness_parallel if what == "stiffness" else compute_element_force_parallel
        try:
            return parallel_fn(list(elements), num_processes=num_processes)
        except Exception as exc:  # the parallel pool failed: compute in this process instead
            log.warning("Parallel %s computation failed: %s, falling back to sequential", what, exc)
    return _object_array([sequential[what](e) for e in elements])


def _refuse_missing(objects: np.ndarray, elements: np.ndarray, element_ids: np.ndarray, what: str) -> None:
    missing = [int(eid) for eid, obj in zip(element_ids, objects) if obj is None]
    if not missing:
        return
    types = sorted({type(e).__name__ for e, obj in zip(elements, objects) if obj is None and e is not None})
    detail = f" ({', '.join(types)})" if types else ""
    raise JobBuildError(f"could not build the {what} of element(s) {missing[:20]}"
                        f"{' ...' if len(missing) > 20 else ''}{detail}; see the log")


@dataclass(frozen=True)
class JobModel:
    """A job directory read into the inputs the runners take (``load_job``).

    Attributes
    ----------
    job_dir : str
        The job directory.
    work_dir : str
        The work directory element builds and runners write to.
    element : dict
        The element dictionary as the runners take it, with the job's section analyses
        (``attach_section_analyses``), ``winkler_curvature`` and the warping options.
    grid : dict
        The grid dictionary.
    material : dict
        The material dictionary.
    section : dict
        The section dictionary.
    precurvature : numpy.ndarray or None
        The pre-curvature of each element (``precurvature.txt``).
    prescribed_displacements : dict or None
        ``{"global_dof", "value"}``: the job's prescribed displacements with the holds of its
        mode-basis supports already merged in, or None when nothing is held.
    point_loads : numpy.ndarray
        The job's point load array (empty when it has none).
    distributed_loads : numpy.ndarray
        The job's distributed load array (empty when it has none).
    follower_load_rows : list or None
        The rows of ``follower_load.txt``, or None without the file.
    settings : dict
        The job's simulation settings, checked against its thermal loads.
    """

    job_dir: str
    work_dir: str
    element: Dict[str, Any]
    grid: Dict[str, Any]
    material: Dict[str, Any]
    section: Dict[str, Any]
    precurvature: Any
    prescribed_displacements: Optional[Dict[str, np.ndarray]]
    point_loads: np.ndarray
    distributed_loads: np.ndarray
    follower_load_rows: Any
    settings: Dict[str, Any]

    def build(self, distributed_loads: Optional[npt.ArrayLike] = None, point_loads: Optional[npt.ArrayLike] = None,
              settings: Optional[Dict[str, Any]] = None, *, mass: bool = False, parallel: bool = False,
              num_processes: Optional[int] = None, work_dir: Optional[str] = None) -> "BuiltJob":
        """Build the elements and their stiffness and force objects, and mass objects with ``mass=True``.

        ``None`` for a load or the settings means the job's own; an empty array means no loads.
        ``work_dir`` (default: the model's) receives the element stiffness and force files.
        Raises ``JobBuildError`` when an element or any of its objects cannot be built, and
        when ``mass=True`` and an element type has no mass matrix.
        """
        point = _loads(point_loads, self.point_loads)
        distributed = _loads(distributed_loads, self.distributed_loads)
        settings = self.settings if settings is None else settings
        work = self.work_dir if work_dir is None else _make_work_folders(work_dir)
        elements = self._elements(point, distributed, settings, parallel, num_processes, work)
        stiffness = _compute(elements, "stiffness", parallel, num_processes)
        _refuse_missing(stiffness, elements, self.element["ids"], "stiffness")
        force = _compute(elements, "force", parallel, num_processes)
        _refuse_missing(force, elements, self.element["ids"], "force vector")
        mass_objects = None
        if mass:
            mass_objects = _compute(elements, "mass", parallel, num_processes)
            _refuse_missing(mass_objects, elements, self.element["ids"], "mass matrix")
        return BuiltJob(model=self, elements=elements, element_objects=stiffness, force_objects=force,
                        mass_objects=mass_objects, point_loads=point, distributed_loads=distributed,
                        settings=settings, work_dir=work, parallel=parallel, num_processes=num_processes)

    def _elements(self, point: np.ndarray, distributed: np.ndarray, settings: Dict[str, Any], parallel: bool,
                  num_processes: Optional[int], work_dir: str) -> np.ndarray:
        made = ElementFactory(job_results_dir=work_dir).create_elements_batch(
            element_ids=self.element["ids"], element_dictionary=self.element, grid_dictionary=self.grid,
            material_dictionary=self.material, section_dictionary=self.section, point_load_array=point,
            distributed_load_array=distributed, precurvature_per_element=self.precurvature,
            simulation_settings=settings, enable_parallel=parallel,
            num_processes=num_processes or os.cpu_count() or 1)
        elements = _object_array(list(made))
        _refuse_missing(elements, elements, self.element["ids"], "element")
        return elements


@dataclass(frozen=True)
class BuiltJob:
    """A ``JobModel``'s elements and their stiffness, force and mass objects (``JobModel.build``).

    ``element_objects`` are the stiffness objects (``K_e``), ``force_objects`` the force objects
    (``F_e``) and ``mass_objects`` the mass objects (``M_e``), or None when not asked for.
    ``point_loads`` and ``distributed_loads`` are the loads the elements were built with, which
    the runners take as well.
    """

    model: JobModel
    elements: np.ndarray
    element_objects: np.ndarray
    force_objects: np.ndarray
    mass_objects: Optional[np.ndarray]
    point_loads: np.ndarray
    distributed_loads: np.ndarray
    settings: Dict[str, Any]
    work_dir: str
    parallel: bool = False
    num_processes: Optional[int] = None

    def with_loads(self, distributed_loads: Optional[npt.ArrayLike] = None,
                   point_loads: Optional[npt.ArrayLike] = None, *, work_dir: Optional[str] = None) -> "BuiltJob":
        """The same beam under other loads: new force objects, the same stiffness and mass objects.

        ``None`` for a load means the job's own (``JobModel.point_loads`` / ``distributed_loads``),
        not this build's; an empty array means no loads. Elements keep their loads from when they
        are built, so they are built again with the new loads; the section analyses are already
        in ``model.element``, so this is cheap, and only the force objects are computed. Give each
        load case its own ``work_dir`` so their force files do not overwrite each other.

        Raises ``ValueError`` when the job's stiffness depends on its load (nonlinear static,
        nonlinear or prestressed buckling, P-delta, nonlinear transient): build those again with
        ``JobModel.build``. Raises ``JobBuildError`` as ``build`` does.
        """
        why = _stiffness_follows_load(self.settings)
        if why is not None:
            raise ValueError(f"with_loads reuses the stiffness, but {why}; use JobModel.build for each load case")
        model = self.model
        point = _loads(point_loads, model.point_loads)
        distributed = _loads(distributed_loads, model.distributed_loads)
        work = self.work_dir if work_dir is None else _make_work_folders(work_dir)
        elements = model._elements(point, distributed, self.settings, self.parallel, self.num_processes, work)
        force = _compute(elements, "force", self.parallel, self.num_processes)
        _refuse_missing(force, elements, model.element["ids"], "force vector")
        return replace(self, elements=elements, force_objects=force, point_loads=point,
                       distributed_loads=distributed, work_dir=work)

    def static_runner_inputs(self, job_name: str = "job") -> Dict[str, Any]:
        """The keyword arguments of ``LinearStaticSimulationRunner`` and ``NonlinearStaticSimulationRunner``.

        Their prescribed displacements are set after construction:
        ``runner.prescribed_displacements = model.prescribed_displacements``.
        """
        m = self.model
        return dict(elements=self.elements, grid_dictionary=m.grid, element_dictionary=m.element,
                    material_dictionary=m.material, section_dictionary=m.section,
                    point_load_array=self.point_loads, distributed_load_array=self.distributed_loads,
                    element_objects=self.element_objects, force_objects=self.force_objects, job_name=job_name,
                    job_results_dir=self.work_dir, simulation_settings=self.settings)


def load_job(job_dir: str, work_dir: str) -> JobModel:
    """Read job directory ``job_dir`` into a ``JobModel``, as ``process_job`` reads it.

    Parses ``element.txt`` (with ``precurvature.txt``), ``grid.txt``, ``material.txt``,
    ``section.txt`` and ``simulation_settings.txt``; attaches the job's section analyses;
    reads ``point_load.txt``, ``distributed_load.txt``, ``prescribed_displacement.txt`` and
    ``follower_load.txt`` where present; and merges the holds of mode-basis supports into the
    prescribed displacements. ``work_dir`` is created with the folders element builds and the
    runners write to (``_WORK_FOLDERS``); the parsers log there too.
    """
    work_dir = _make_work_folders(work_dir)

    def path(name: str) -> str:
        return os.path.join(job_dir, name)

    element: Dict[str, Any] = ElementParser(filepath=path("element.txt"),
                                            job_results_dir=work_dir).parse()["element_dictionary"]
    precurvature, winkler = parse_precurvature(path("precurvature.txt"), element["ids"], with_winkler=True)
    element["winkler_curvature"] = winkler
    grid = GridParser(filepath=path("grid.txt"), job_results_dir=work_dir).parse()["grid_dictionary"]
    material = MaterialParser(filepath=path("material.txt"), job_results_dir=work_dir).parse()["material_dictionary"]
    section = SectionParser(filepath=path("section.txt"), job_results_dir=work_dir).parse()["section_dictionary"]

    settings = parse_simulation_settings(path("simulation_settings.txt"))
    element = attach_section_analyses(job_dir, element, geometric_stiffness=_needs_geometric_stiffness(settings))
    _check_thermal_job(element, settings)
    warping = settings.get("warping", {})
    element = {**element, "_warping_config": {"strict_gamma": bool(warping.get("strict_gamma", False))}}

    point = parse_point_load(path("point_load.txt")) if os.path.exists(path("point_load.txt")) else np.array([])
    distributed = (parse_distributed_load(path("distributed_load.txt"))
                   if os.path.exists(path("distributed_load.txt")) else np.array([]))

    held: Optional[Dict[str, np.ndarray]] = None
    if os.path.exists(path("prescribed_displacement.txt")):
        rows = parse_prescribed_displacement(path("prescribed_displacement.txt"),
                                             dof_per_node=mesh_dof_per_node(element))
        if len(rows["global_dof"]) > 0:
            held = {"global_dof": rows["global_dof"], "value": rows["value"]}
            log.info(f"Loaded {len(held['global_dof'])} prescribed displacement conditions")
    if element.get(HOLDS_KEY):
        held = merge_holds(held, element[HOLDS_KEY], mesh_dof_per_node(element))
    if "mode_basis_node_frames" in element or element.get("extra_dofs") is not None:
        dpn = mesh_dof_per_node(element)
        nodes = set(element.get(HOLDS_KEY) or {})
        if held is not None:
            nodes |= {int(g) // dpn for g in np.asarray(held["global_dof"])}
        for msg in mesh_warnings(element, grid, nodes):
            log.warning(msg)

    follower = parse_follower_load(path(FOLLOWER_LOAD_FILE)) if os.path.exists(path(FOLLOWER_LOAD_FILE)) else None
    return JobModel(job_dir=job_dir, work_dir=work_dir, element=element, grid=grid, material=material,
                    section=section, precurvature=precurvature, prescribed_displacements=held, point_loads=point,
                    distributed_loads=distributed, follower_load_rows=follower, settings=settings)
