# run_job.py
#
# Runs jobs in batches of 4 by default (--parallel-jobs 4), with 2 cores per job
# (--cores-per-job 2). The next batch starts only after all jobs in the current
# batch have completed and written results. Use --serial to run one job at a time
# and disable in-job parallelism. When running many jobs (e.g. 6×12), the machine
# may crash or freeze due to memory (parallel workers per job), disk, or CPU/thermal;
# use --serial or reduce --parallel-jobs / --cores-per-job if needed.

import os
import sys
import glob
import logging
import time
import concurrent.futures
import numpy as np
import psutil
import shutil
import platform
import datetime
import uuid
from tabulate import tabulate
#import cpuinfo
import subprocess
from typing import List

from onedfem.workflow_orchestrator.run_manifest import write_run_manifest

from onedfem.paths import project_root

# jobs/ and results/ live under the project root (the repository in a source checkout)
fem_model_root = str(project_root())

# Parsing class imports

from onedfem.pre_processing.parsing.element_parser import ElementParser
from onedfem.pre_processing.parsing.grid_parser import GridParser
from onedfem.pre_processing.parsing.material_parser import MaterialParser
from onedfem.pre_processing.parsing.section_parser import SectionParser

from onedfem.pre_processing.parsing.simulation_settings_parser import parse_simulation_settings
from onedfem.pre_processing.parsing.point_load_parser import parse_point_load
from onedfem.pre_processing.parsing.distributed_load_parser import parse_distributed_load
from onedfem.pre_processing.parsing.prescribed_displacement_parser import parse_prescribed_displacement
from onedfem.pre_processing.element_library.dof_layout import mesh_dof_per_node
from onedfem.pre_processing.section_job import attach_section_analyses
from onedfem.pre_processing.thermal_loads import THERMAL_KEY
from onedfem.pre_processing.parsing.precurvature_parser import parse_precurvature

#from onedfem.pre_processing.element_library.element_factory import ElementFactory # lazy import in process job

# Configure logging for the main process
def configure_logging(log_file_path):
    """Configures logging for the application."""
    logger = logging.getLogger("run_job")
    logger.setLevel(logging.DEBUG)

    for handler in logger.handlers[:]:
        logger.removeHandler(handler)

    file_handler = logging.FileHandler(log_file_path, mode="w", encoding="utf-8")
    stream_handler = logging.StreamHandler(sys.stdout)

    formatter = logging.Formatter("%(asctime)s - %(levelname)s - %(message)s")
    file_handler.setFormatter(formatter)
    stream_handler.setFormatter(formatter)

    logger.addHandler(file_handler)
    logger.addHandler(stream_handler)

    logger.debug(f"🔧 Logging configured — output will be written to: {log_file_path}")
    return logger

def configure_child_logging(job_results_dir):
    """Configure logging so orchestrator + simulation_runner share ``logs/process_job.log``.

    The root logger receives the job log file and stdout; ``simulation_runner`` /
    ``processing`` INFO records propagate here (unlike a logger-only child handler).
    """
    try:
        if hasattr(sys.stdout, "reconfigure"):
            sys.stdout.reconfigure(encoding="utf-8", errors="replace")
        if hasattr(sys.stderr, "reconfigure"):
            sys.stderr.reconfigure(encoding="utf-8", errors="replace")
    except OSError:
        pass

    log_file_path = os.path.join(job_results_dir, "logs", "process_job.log")
    formatter = logging.Formatter("%(asctime)s - %(levelname)s - %(message)s")

    root = logging.getLogger()
    for h in root.handlers[:]:
        root.removeHandler(h)
    root.setLevel(logging.INFO)

    file_handler = logging.FileHandler(log_file_path, mode="w", encoding="utf-8")
    file_handler.setFormatter(formatter)
    file_handler.setLevel(logging.INFO)
    root.addHandler(file_handler)

    stream_handler = logging.StreamHandler(sys.stdout)
    stream_handler.setFormatter(formatter)
    stream_handler.setLevel(logging.INFO)
    root.addHandler(stream_handler)

    logger = logging.getLogger(f"child_{os.getpid()}")
    logger.handlers.clear()
    logger.setLevel(logging.INFO)
    logger.propagate = True
    return logger

def get_machine_specs():
    """Returns extended system specifications as a formatted string."""
    #cpu_info = cpuinfo.get_cpu_info()
    #cpu_name = cpu_info.get('brand_raw', platform.processor())
    logical_cores = psutil.cpu_count(logical=True)
    physical_cores = psutil.cpu_count(logical=False)
    total_ram = psutil.virtual_memory().total / (1024 ** 3)
    disk_total, _, disk_free = shutil.disk_usage("/")

    specs = (
        f"Machine Specifications:\n"
        f"   - OS: {platform.system()} {platform.release()} ({platform.version()})\n"
        #f"   - CPU: {cpu_name}\n"
        f"       • Logical cores: {logical_cores}\n"
        f"       • Physical cores: {physical_cores}\n"
        f"   - RAM: {total_ram:.2f} GB\n"
        f"   - Disk: {disk_total / (1024 ** 3):.2f} GB total, {disk_free / (1024 ** 3):.2f} GB free\n"
        f"   - Python Version: {platform.python_version()} ({sys.executable})\n"
    )

    try:
        result = subprocess.check_output("wmic path win32_VideoController get name", shell=True)
        gpus = result.decode().split('\n')[1:]
        gpus = [g.strip() for g in gpus if g.strip()]
        specs += f"   - GPU(s): {', '.join(gpus)}\n"
    except Exception:
        specs += "   - GPU(s): Unable to detect (requires Windows & WMIC)\n"

    return specs

def track_usage():
    """Returns current memory, disk, and CPU usage."""
    process = psutil.Process(os.getpid())
    return {
        "Memory (MB)": process.memory_info().rss / (1024 * 1024),
        "Disk (GB)": psutil.disk_usage('/').used / (1024 ** 3),
        "CPU (%)": process.cpu_percent(interval=0.1)
    }

def setup_job_results_directory(case_name: str) -> str:
    """
    Creates the main job results directory with standard subdirectories.
    Returns the absolute path to the created directory.

    Raises:
        ValueError: If case_name is invalid
        OSError: If directories cannot be created
    """
    if not isinstance(case_name, str) or not case_name.strip():
        raise ValueError("case_name must be a non-empty string")

    timestamp = datetime.datetime.now().strftime('%Y-%m-%d_%H-%M-%S-%f')
    pid = os.getpid()
    uid = uuid.uuid4().hex[:8]

    # Protect against injection or filesystem exploits
    sanitized_case = case_name.replace(os.sep, "_").replace(" ", "_")

    results_base = os.path.join(fem_model_root, "results")
    job_results_dir = os.path.join(results_base, f"{sanitized_case}_{timestamp}_pid{pid}_{uid}")

    try:
        os.makedirs(job_results_dir, exist_ok=False)
    except FileExistsError:
        raise RuntimeError(f"Job directory already exists: {job_results_dir}")
    except OSError as e:
        raise RuntimeError(f"Failed to create main job directory: {e}") from e

    subdirs: List[str] = [
        "element_stiffness_matrices",
        "element_force_vectors",
        "primary_results",
        "secondary_results",
        "logs",
        "maps",
        "diagnostics"
    ]

    for subdir in subdirs:
        full_path = os.path.join(job_results_dir, subdir)
        try:
            os.makedirs(full_path, exist_ok=False)
        except FileExistsError:
            raise RuntimeError(f"Subdirectory already exists unexpectedly: {full_path}")
        except OSError as e:
            raise RuntimeError(f"Failed to create subdirectory: {full_path} -> {e}") from e

    # Optional: Confirm permissions and structure
    for subdir in subdirs:
        full_path = os.path.join(job_results_dir, subdir)
        if not os.access(full_path, os.W_OK):
            raise PermissionError(f"Subdirectory not writable: {full_path}")

    return job_results_dir



def _write_stress_files(job_dir, job_results_dir, element_dictionary, elements, runner, solver_type,
                        simulation_settings, element_objects=None) -> None:
    """Wall and section stress files of a solved job (thin-walled or 2D sections).

    Linear static jobs, nonlinear static jobs whose elements are all corotational (the
    stresses of each element's local deformation) and eigen jobs (one block of rows per
    mode shape, as the solver normalises them), at the element mid-points or at the
    stations of ``stress_stations.txt``. Static jobs with ``ply_strength.txt`` also write
    the ply failure exposures and margins at every element's Gauss points
    (``post_processing/failure/ply_failure.py``).
    """
    tw = element_dictionary.get("thin_walled_analysis_per_element")
    solid = element_dictionary.get("solid_analysis_per_element")
    if tw is None and solid is None:
        return
    U, modes = None, None
    if solver_type == "static":
        nonlinear = simulation_settings.get("_resolved_static_kind", "linear") == "nonlinear"
        if nonlinear and not all(hasattr(el, "local_deformation") for el in elements):
            return          # total-Lagrangian elements: no small-strain recovery
        U = getattr(runner, "U_global", None)
        if U is None:
            return
    elif solver_type == "eigen":
        modes = getattr(runner, "vibration_mode_shapes", None)
        if modes is None:
            return
        U = np.zeros(np.asarray(modes).shape[0])
    else:
        return
    from onedfem.post_processing.stations import read_stress_stations, read_wall_points

    stations = read_stress_stations(job_dir)
    if tw is not None:
        from onedfem.post_processing.thin_walled.wall_stresses import write_wall_stresses

        write_wall_stresses(job_results_dir, elements, tw, U, stations=stations, modes=modes,
                            wall_points=read_wall_points(job_dir))
    if solid is not None:
        from onedfem.post_processing.solid.section_stresses import write_section_stresses

        write_section_stresses(job_results_dir, elements, solid, U, stations=stations, modes=modes)
    if modes is None and element_objects is not None:
        from onedfem.post_processing.failure.ply_failure import write_ply_failure

        write_ply_failure(job_dir, job_results_dir, elements, element_objects, U, thin_walled=tw, solid=solid)

def _write_section_force_checks(job_dir, job_results_dir, element_dictionary, elements) -> None:
    """Ply checks and their envelope under the section forces of ``section_forces.txt``, whatever the
    analysis type (``post_processing/failure/section_force_checks.py``)."""
    from onedfem.pre_processing.parsing.section_forces_parser import SECTION_FORCES_FILE

    if not os.path.exists(os.path.join(job_dir, SECTION_FORCES_FILE)):
        return
    from onedfem.post_processing.failure.section_force_checks import (
        write_section_force_checks,
        write_section_force_sensitivity,
    )

    tw = element_dictionary.get("thin_walled_analysis_per_element")
    solid = element_dictionary.get("solid_analysis_per_element")
    write_section_force_checks(job_dir, job_results_dir, elements, tw, solid)
    write_section_force_sensitivity(job_dir, job_results_dir, elements, tw, solid)


def _needs_geometric_stiffness(simulation_settings) -> bool:
    """Whether the job assembles geometric stiffness: buckling, or a P-delta static solve."""
    solver_type = str(simulation_settings.get("type", "")).lower()
    second_order = str((simulation_settings.get("static") or {}).get("second_order", "none")).lower()
    return solver_type == "buckling" or (solver_type == "static" and second_order != "none")


def _check_thermal_job(element_dictionary, simulation_settings) -> None:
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


def _write_layup_sensitivity(job_dir, job_results_dir, element_dictionary, elements, runner, solver_type,
                             simulation_settings, element_objects=None) -> None:
    """``layup_sensitivity.csv`` of a linear static, eigen or linear buckling job with ``layup_sensitivity.txt``
    (``post_processing/sensitivity/layup_sensitivity.py``)."""
    from onedfem.pre_processing.element_library.rotating_frame import rotation_from_settings
    from onedfem.pre_processing.parsing.layup_sensitivity_parser import LAYUP_SENSITIVITY_FILE

    if not os.path.exists(os.path.join(job_dir, LAYUP_SENSITIVITY_FILE)):
        return
    static_kind = simulation_settings.get("_resolved_static_kind", "linear")
    second_order = str((simulation_settings.get("static") or {}).get("second_order", "none")).lower()
    from onedfem.pre_processing.parsing.simulation_settings_resolution import effective_buckling_config

    bk = effective_buckling_config(simulation_settings)
    nonlinear_buckling = bk["nonlinear_buckling"] or bk["buckling_prestress"] != "linear_static"
    if (solver_type not in ("static", "eigen", "buckling") or (solver_type == "static" and static_kind != "linear")
            or (solver_type == "buckling" and nonlinear_buckling)
            or second_order != "none" or rotation_from_settings(simulation_settings) is not None):
        raise ValueError(f"{LAYUP_SENSITIVITY_FILE} needs a linear static, eigen or linear buckling job without "
                         "second-order or rotation terms")
    from onedfem.post_processing.sensitivity.layup_sensitivity import write_layup_sensitivity

    write_layup_sensitivity(job_dir, job_results_dir, element_dictionary, elements, runner, solver_type,
                            element_objects=element_objects)


def process_job(job_dir, job_results_dir, job_times, job_start_end_times, force_serial=False, max_processes_per_job=None):
    """Processes a single FEM simulation job.

    When force_serial is True, disables per-job parallelism (element instantiation
    and stiffness/force computation) to reduce memory use and avoid machine
    instability when running many jobs (e.g. 6×12). Use --serial when the machine
    crashes or freezes on large batch runs.
    When max_processes_per_job is set (e.g. 2), caps in-job parallelism to that
    many processes per job when running multiple jobs in parallel.
    """

    case_name = os.path.basename(job_dir)
    logger = configure_child_logging(job_results_dir)
    logger.info(f"🟢 Starting job: {case_name}")

    start_time = time.time()
    usage_start = track_usage()
    performance_log_path = os.path.join(job_results_dir, "logs", "job_performance.log")
    performance_data = [["Step", "Time (s)", "Memory (MB)", "Disk (GB)", "CPU (%)"]]

    try:
        # --- PARSING INPUT FILES ---
        step_start = time.time()


        element_dictionary = ElementParser(
            filepath=os.path.join(job_dir, "element.txt"),
            job_results_dir=job_results_dir
        ).parse()["element_dictionary"]

        precurvature_per_element, winkler_per_element = parse_precurvature(
            os.path.join(job_dir, "precurvature.txt"),
            element_dictionary["ids"],
            with_winkler=True,
        )
        element_dictionary["winkler_curvature"] = winkler_per_element

        grid_dictionary = GridParser(
            filepath=os.path.join(job_dir, "grid.txt"),
            job_results_dir=job_results_dir
        ).parse()["grid_dictionary"]

        material_dictionary = MaterialParser(
            filepath=os.path.join(job_dir, "material.txt"),
            job_results_dir=job_results_dir
        ).parse()["material_dictionary"]

        section_dictionary = SectionParser(
            filepath=os.path.join(job_dir, "section.txt"),
            job_results_dir=job_results_dir
        ).parse()["section_dictionary"]

        simulation_settings = parse_simulation_settings(os.path.join(job_dir, "simulation_settings.txt"))
        element_dictionary = attach_section_analyses(
            job_dir, element_dictionary, geometric_stiffness=_needs_geometric_stiffness(simulation_settings))
        _check_thermal_job(element_dictionary, simulation_settings)
        warping_cfg = simulation_settings.get("warping", {})
        element_dictionary = {
            **element_dictionary,
            "_warping_config": {
                "strict_gamma": bool(warping_cfg.get("strict_gamma", False)),
            },
        }
        if force_serial:
            if "parallel" not in simulation_settings:
                simulation_settings["parallel"] = {}
            simulation_settings["parallel"]["enable_parallel_instantiation"] = False
            simulation_settings["parallel"]["enable_parallel_computation"] = False
            logger.info("Serial mode: per-job parallelism disabled (single process).")
        point_load_array = np.array([])
        distributed_load_array = np.array([])
        prescribed_displacement_dict = None

        point_load_path = os.path.join(job_dir, "point_load.txt")
        if os.path.exists(point_load_path):
            point_load_array = parse_point_load(point_load_path)

        distributed_load_path = os.path.join(job_dir, "distributed_load.txt")
        if os.path.exists(distributed_load_path):
            distributed_load_array = parse_distributed_load(distributed_load_path)

        prescribed_displacement_path = os.path.join(job_dir, "prescribed_displacement.txt")
        if os.path.exists(prescribed_displacement_path):
            _dpn_mesh = mesh_dof_per_node(element_dictionary)
            prescribed_displacement_dict = parse_prescribed_displacement(
                prescribed_displacement_path,
                dof_per_node=_dpn_mesh,
            )
            # Convert to format expected by ModifyGlobalSystem
            if len(prescribed_displacement_dict['global_dof']) > 0:
                prescribed_displacement_dict = {
                    'global_dof': prescribed_displacement_dict['global_dof'],
                    'value': prescribed_displacement_dict['value']
                }
                logger.info(f"Loaded {len(prescribed_displacement_dict['global_dof'])} prescribed displacement conditions")
            else:
                prescribed_displacement_dict = None

        from onedfem.pre_processing.mode_basis_supports import HOLDS_KEY, merge_holds, mesh_warnings

        if element_dictionary.get(HOLDS_KEY):
            prescribed_displacement_dict = merge_holds(
                prescribed_displacement_dict, element_dictionary[HOLDS_KEY], mesh_dof_per_node(element_dictionary)
            )
        if "mode_basis_node_frames" in element_dictionary or element_dictionary.get("extra_dofs") is not None:
            _dpn_w = mesh_dof_per_node(element_dictionary)
            _nodes = set(element_dictionary.get(HOLDS_KEY) or {})
            if prescribed_displacement_dict is not None:
                _nodes |= {int(g) // _dpn_w for g in np.asarray(prescribed_displacement_dict["global_dof"])}
            for _msg in mesh_warnings(element_dictionary, grid_dictionary, _nodes):
                logger.warning(_msg)

        parsing_time = time.time() - step_start
        performance_data.append(["Parsing", parsing_time, *track_usage().values()])

        # --- ELEMENT INSTANTIATION -----------------------------------------------
        step_start = time.time()

        element_ids = element_dictionary["ids"]          # (Ne,) NumPy array

        from onedfem.pre_processing.element_library.element_factory import ElementFactory
        factory = ElementFactory(job_results_dir=job_results_dir)

        # Get parallel configuration for element instantiation
        parallel_config = simulation_settings.get("parallel", {})
        enable_parallel_instantiation = parallel_config.get("enable_parallel_instantiation", True)
        num_processes_instantiation = parallel_config.get("num_processes", "auto")
        
        # Handle "auto" for num_processes
        if num_processes_instantiation == "auto":
            num_processes_instantiation = os.cpu_count() or 1
        elif isinstance(num_processes_instantiation, str):
            try:
                num_processes_instantiation = int(num_processes_instantiation)
            except ValueError:
                logger.warning(f"Invalid num_processes value '{num_processes_instantiation}', using 'auto'")
                num_processes_instantiation = os.cpu_count() or 1
        if max_processes_per_job is not None:
            num_processes_instantiation = min(num_processes_instantiation, max_processes_per_job)

        all_elements = factory.create_elements_batch(
            element_ids            = element_ids,
            element_dictionary     = element_dictionary,
            grid_dictionary        = grid_dictionary,
            material_dictionary    = material_dictionary,
            section_dictionary     = section_dictionary,
            point_load_array       = point_load_array,
            distributed_load_array = distributed_load_array,
            precurvature_per_element = precurvature_per_element,
            simulation_settings    = simulation_settings,
            enable_parallel        = enable_parallel_instantiation,
            num_processes          = num_processes_instantiation,
        )

        # -------------------------------------------------------------------------
        if any(elem is None for elem in all_elements):
            logger.error(f"❌ Error: Some elements failed to instantiate in {case_name}.")
            raise ValueError(f"❌ Invalid elements detected in {case_name}.")

        required_dirs = [
            os.path.join(job_results_dir, "element_stiffness_matrices"),
            os.path.join(job_results_dir, "element_force_vectors"),
        ]
        for d in required_dirs:
            if not os.path.exists(d):
                logger.error(f"Missing required directory: {d}")
                raise FileNotFoundError(f"Directory not created: {d}")

        element_creation_time = time.time() - step_start
        performance_data.append(
            ["Element Instantiation", element_creation_time, *track_usage().values()]
        )

        # --- ELEMENT COMPUTATIONS ---
        # Get parallel configuration
        parallel_config = simulation_settings.get("parallel", {})
        enable_parallel_computation = parallel_config.get("enable_parallel_computation", True)
        num_processes = parallel_config.get("num_processes", "auto")
        
        # Handle "auto" for num_processes
        if num_processes == "auto":
            num_processes = os.cpu_count() or 1
        elif isinstance(num_processes, str):
            try:
                num_processes = int(num_processes)
            except ValueError:
                logger.warning(f"Invalid num_processes value '{num_processes}', using 'auto'")
                num_processes = os.cpu_count() or 1
        if max_processes_per_job is not None:
            num_processes = min(num_processes, max_processes_per_job)

        # Compute element stiffness matrices
        step_start = time.time()
        if enable_parallel_computation:
            try:
                from onedfem.pre_processing.element_library.parallel_compute import compute_element_stiffness_parallel
                element_objects = compute_element_stiffness_parallel(
                    all_elements,
                    num_processes=num_processes
                )
            except Exception as e:
                logger.warning(f"Parallel stiffness computation failed: {e}, falling back to sequential")
                vectorized_stiffness = np.vectorize(lambda elem: elem.element_stiffness_matrix() if elem else None, otypes=[object])
                element_objects = vectorized_stiffness(all_elements)
        else:
            vectorized_stiffness = np.vectorize(lambda elem: elem.element_stiffness_matrix() if elem else None, otypes=[object])
            element_objects = vectorized_stiffness(all_elements)
        stiffness_time = time.time() - step_start
        performance_data.append(["Element Stiffness Computation", stiffness_time, *track_usage().values()])

        # Compute element force vectors
        step_start = time.time()
        if enable_parallel_computation:
            try:
                from onedfem.pre_processing.element_library.parallel_compute import compute_element_force_parallel
                force_objects = compute_element_force_parallel(
                    all_elements,
                    num_processes=num_processes
                )
            except Exception as e:
                logger.warning(f"Parallel force computation failed: {e}, falling back to sequential")
                vectorized_force = np.vectorize(lambda elem: elem.element_force_vector() if elem else None, otypes=[object])
                force_objects = vectorized_force(all_elements)
        else:
            vectorized_force = np.vectorize(lambda elem: elem.element_force_vector() if elem else None, otypes=[object])
            force_objects = vectorized_force(all_elements)
        force_time = time.time() - step_start
        performance_data.append(["Element Force Computation", force_time, *track_usage().values()])

        # Validate no None in element/force objects (e.g. from failed parallel fallback or disk errors)
        elem_none = sum(1 for o in element_objects if o is None)
        force_none = sum(1 for o in force_objects if o is None)
        if elem_none or force_none:
            raise RuntimeError(
                f"Cannot run simulation: {elem_none} element object(s) and {force_none} force object(s) are None. "
                "Check disk space and logs (e.g. [Errno 28] No space left on device)."
            )

        # Compute element mass matrices when needed (spectral, transient, harmonic, etc.)
        solver_type = simulation_settings.get("type", "").lower()
        element_mass_matrices = None
        if solver_type in (
            "modal",
            "dynamic",
            "eigen",
            "buckling",
            "harmonic",
            "transient",
        ):
            step_start = time.time()
            from onedfem.pre_processing.element_library.parallel_compute import (
                compute_element_mass_parallel,
                compute_element_mass_sequential,
            )
            if enable_parallel_computation:
                try:
                    mass_objects = compute_element_mass_parallel(
                        all_elements,
                        num_processes=num_processes
                    )
                except Exception as e:
                    logger.warning(f"Parallel mass computation failed: {e}, falling back to sequential")
                    mass_objects = compute_element_mass_sequential(all_elements)
            else:
                mass_objects = compute_element_mass_sequential(all_elements)
            mass_none = sum(1 for o in mass_objects if o is None)
            if mass_none:
                missing_types = sorted(
                    {
                        elem.__class__.__name__
                        for obj, elem in zip(mass_objects, all_elements)
                        if obj is None and elem is not None
                    }
                )
                detail = f" Missing or unsupported types: {', '.join(missing_types)}." if missing_types else ""
                raise RuntimeError(
                    f"Cannot run {solver_type} simulation: {mass_none} element(s) lack a usable "
                    f"element_mass_matrix() (NotImplementedError or error).{detail} "
                    "See docs/d/D2_api_standards.md (mixed meshes / modal–dynamic)."
                )
            element_mass_matrices = np.array([obj.M_e for obj in mass_objects], dtype=object)
            performance_data.append(["Element Mass Computation", time.time() - step_start, *track_usage().values()])

        # --- SIMULATION EXECUTION ---
        step_start = time.time()

        if solver_type == "static":
            resolved = simulation_settings.get("_resolved_static_kind", "linear")
            if resolved == "nonlinear":
                from onedfem.simulation_runner.static.nonlinear_static_simulation import NonlinearStaticSimulationRunner

                runner = NonlinearStaticSimulationRunner(
                    elements=all_elements,
                    grid_dictionary=grid_dictionary,
                    element_dictionary=element_dictionary,
                    material_dictionary=material_dictionary,
                    section_dictionary=section_dictionary,
                    point_load_array=point_load_array,
                    distributed_load_array=distributed_load_array,
                    element_objects=element_objects,
                    force_objects=force_objects,
                    job_name=case_name,
                    job_results_dir=job_results_dir,
                    simulation_settings=simulation_settings,
                )
            else:
                from onedfem.simulation_runner.static.linear_static_simulation import LinearStaticSimulationRunner

                runner = LinearStaticSimulationRunner(
                    elements=all_elements,
                    grid_dictionary=grid_dictionary,
                    element_dictionary=element_dictionary,
                    material_dictionary=material_dictionary,
                    section_dictionary=section_dictionary,
                    point_load_array=point_load_array,
                    distributed_load_array=distributed_load_array,
                    element_objects=element_objects,
                    force_objects=force_objects,
                    job_name=case_name,
                    job_results_dir=job_results_dir,
                    simulation_settings=simulation_settings,
                )
            if prescribed_displacement_dict is not None:
                runner.prescribed_displacements = prescribed_displacement_dict
            from onedfem.processing.static.follower_loads import FOLLOWER_LOAD_FILE, parse_follower_load

            follower_path = os.path.join(job_dir, FOLLOWER_LOAD_FILE)
            if os.path.exists(follower_path):
                if resolved != "nonlinear":
                    raise ValueError(f"{FOLLOWER_LOAD_FILE} needs a nonlinear static job (a follower load "
                                     "turns with the structure)")
                runner.follower_load_rows = parse_follower_load(follower_path)

        elif solver_type == "eigen":
            from onedfem.simulation_runner.eigen.eigen_simulation import EigenSimulationRunner

            element_stiffness_matrices = np.array([obj.K_e for obj in element_objects], dtype=object)
            eigen_settings = {
                "elements": all_elements,
                "mesh_dictionary": {
                    "node_ids": grid_dictionary.get("ids", []),
                    "coordinates": grid_dictionary.get("coordinates", []),
                },
                "element_stiffness_matrices": element_stiffness_matrices,
                "element_mass_matrices": element_mass_matrices,
                "element_dictionary": element_dictionary,
                "grid_dictionary": grid_dictionary,
                "material_dictionary": material_dictionary,
                "section_dictionary": section_dictionary,
                "point_load_array": point_load_array,
                "distributed_load_array": distributed_load_array,
                "job_results_dir": job_results_dir,
                "simulation_settings": simulation_settings,
                "element_objects": element_objects,
                "force_objects": force_objects,
                "prescribed_displacement_dict": prescribed_displacement_dict,
            }
            runner = EigenSimulationRunner(eigen_settings, case_name)

        elif solver_type == "buckling":
            element_stiffness_matrices = np.array([obj.K_e for obj in element_objects], dtype=object)
            buckling_settings = {
                "elements": all_elements,
                "mesh_dictionary": {
                    "node_ids": grid_dictionary.get("ids", []),
                    "coordinates": grid_dictionary.get("coordinates", []),
                },
                "element_stiffness_matrices": element_stiffness_matrices,
                "element_mass_matrices": element_mass_matrices,
                "element_dictionary": element_dictionary,
                "grid_dictionary": grid_dictionary,
                "material_dictionary": material_dictionary,
                "section_dictionary": section_dictionary,
                "point_load_array": point_load_array,
                "distributed_load_array": distributed_load_array,
                "job_results_dir": job_results_dir,
                "simulation_settings": simulation_settings,
                "element_objects": element_objects,
                "force_objects": force_objects,
                "prescribed_displacement_dict": prescribed_displacement_dict,
            }
            bk_cfg = simulation_settings.get("buckling") or {}
            if bool(bk_cfg.get("nonlinear_buckling", False)):
                from onedfem.simulation_runner.buckling.nonlinear_buckling_simulation import (
                    NonlinearBucklingSimulationRunner,
                )

                runner = NonlinearBucklingSimulationRunner(buckling_settings, case_name)
            else:
                from onedfem.simulation_runner.buckling.buckling_simulation import LinearBucklingSimulationRunner

                runner = LinearBucklingSimulationRunner(buckling_settings, case_name)

        elif solver_type == "harmonic":
            from onedfem.simulation_runner.harmonic.harmonic_simulation import HarmonicSimulationRunner

            element_stiffness_matrices = np.array([obj.K_e for obj in element_objects], dtype=object)
            harmonic_settings = {
                "elements": all_elements,
                "mesh_dictionary": {
                    "node_ids": grid_dictionary.get("ids", []),
                    "coordinates": grid_dictionary.get("coordinates", []),
                },
                "element_stiffness_matrices": element_stiffness_matrices,
                "element_mass_matrices": element_mass_matrices,
                "element_dictionary": element_dictionary,
                "grid_dictionary": grid_dictionary,
                "material_dictionary": material_dictionary,
                "section_dictionary": section_dictionary,
                "point_load_array": point_load_array,
                "distributed_load_array": distributed_load_array,
                "job_results_dir": job_results_dir,
                "simulation_settings": simulation_settings,
                "element_objects": element_objects,
                "force_objects": force_objects,
                "prescribed_displacement_dict": prescribed_displacement_dict,
                "job_dir": job_dir,
            }
            runner = HarmonicSimulationRunner(harmonic_settings, case_name)

        elif solver_type in ("transient", "dynamic"):
            from onedfem.simulation_runner.transient.dynamic_simulation import TransientSimulationRunner
            # a list, not np.array(..., dtype=object): equal-shaped matrices would stack into one 3D array
            element_stiffness_matrices_dyn = [obj.K_e for obj in element_objects]
            dynamic_settings = {
                "elements": all_elements,
                "mesh_dictionary": {
                    "node_ids": grid_dictionary.get("ids", []),
                    "coordinates": grid_dictionary.get("coordinates", []),
                },
                "element_dictionary": element_dictionary,
                "grid_dictionary": grid_dictionary,
                "material_dictionary": material_dictionary,
                "section_dictionary": section_dictionary,
                "element_stiffness_matrices": element_stiffness_matrices_dyn,
                "element_mass_matrices": element_mass_matrices,
                "point_load_array": point_load_array,
                "distributed_load_array": distributed_load_array,
                "element_objects": element_objects,
                "force_objects": force_objects,
                "prescribed_displacement_dict": prescribed_displacement_dict,
                "job_results_dir": job_results_dir,
                "simulation_settings": simulation_settings,
                "job_dir": job_dir,
            }
            runner = TransientSimulationRunner(settings=dynamic_settings, job_name=case_name)
            from onedfem.processing.static.follower_loads import FOLLOWER_LOAD_FILE, parse_follower_load

            follower_path = os.path.join(job_dir, FOLLOWER_LOAD_FILE)
            if os.path.exists(follower_path):
                # the runner refuses them unless [Transient] nonlinear = true
                runner.follower_load_rows = parse_follower_load(follower_path)

        else:
            logger.error(f"❌ Unknown simulation type: '{solver_type}'")
            raise ValueError(f"Unknown simulation type: '{solver_type}'")

        runner.run()
        _write_stress_files(job_dir, job_results_dir, element_dictionary, all_elements, runner,
                            solver_type, simulation_settings, element_objects=element_objects)
        _write_layup_sensitivity(job_dir, job_results_dir, element_dictionary, all_elements, runner,
                                 solver_type, simulation_settings, element_objects=element_objects)
        _write_section_force_checks(job_dir, job_results_dir, element_dictionary, all_elements)
        simulation_time = time.time() - step_start
        performance_data.append(["Full Simulation", simulation_time, *track_usage().values()])

        # --- Final Tracking ---
        end_time = time.time()
        usage_end = track_usage()
        job_times[case_name] = {"total_time": end_time - start_time}
        job_start_end_times[case_name] = (start_time, end_time)

        parallel_jobs = [
            job for job, (s, e) in job_start_end_times.items()
            if (s < end_time and e > start_time) and job != case_name
        ]

        with open(performance_log_path, "w") as f:
            f.write(get_machine_specs() + "\n")
            f.write(f"Job: {case_name}\n")
            f.write(f"Timestamp (job start): {datetime.datetime.now().strftime('%Y-%m-%d_%H-%M-%S-%f')}\n")
            f.write(f"Total Time: {end_time - start_time:.2f} sec\n\n")
            f.write(tabulate(performance_data, headers="firstrow", tablefmt="grid") + "\n\n")
            f.write(f"Parallel Jobs: {', '.join(parallel_jobs) if parallel_jobs else 'None'}\n")
            f.write(f"Start Memory: {usage_start['Memory (MB)']:.2f} MB | End Memory: {usage_end['Memory (MB)']:.2f} MB\n")
            f.write(f"Start Disk Usage: {usage_start['Disk (GB)']:.2f} GB | End Disk Usage: {usage_end['Disk (GB)']:.2f} GB\n")
            f.write(f"Start CPU: {usage_start['CPU (%)']:.2f}% | End CPU: {usage_end['CPU (%)']:.2f}%\n")

        manifest_path = write_run_manifest(
            job_results_dir=job_results_dir,
            job_name=case_name,
            job_dir=job_dir,
            wall_time_sec=end_time - start_time,
            simulation_settings=simulation_settings,
            solver_status=_solver_status(runner),
        )
        if manifest_path is not None:
            logger.info("Run manifest written: %s", manifest_path)

    except Exception as e:
        logger.error(f"❌ Error in job {case_name}: {e}", exc_info=True)
        traceback_path = os.path.join(job_results_dir, "logs", "traceback.log")
        try:
            with open(traceback_path, "w") as f:
                import traceback
                traceback.print_exc(file=f)
        except Exception as trace_err:
            logger.error(f"⚠️ Failed to write traceback file: {trace_err}", exc_info=True)


def _solver_status(runner) -> dict | None:
    """Convergence status of a nonlinear static run for the run manifest (None for other runs)."""
    status = getattr(runner, "result_status", None)
    if status is None:
        return None
    return {
        "result_status": status,
        "newton_converged": bool(getattr(runner, "newton_converged", False)),
        "load_factor_reached": float(getattr(runner, "load_factor_reached", 0.0)),
        "load_increments_completed": int(getattr(runner, "load_increments_completed", 0)),
        "load_increments_requested": int(getattr(runner, "load_increments_requested", 0)),
    }


def _run_one_job(job_dir, job_results_dir, force_serial, max_processes_per_job):
    """Worker for process pool: run one job and return timing data for main to merge."""
    job_times = {}
    job_start_end_times = {}
    process_job(
        job_dir,
        job_results_dir,
        job_times,
        job_start_end_times,
        force_serial=force_serial,
        max_processes_per_job=max_processes_per_job,
    )
    case_name = os.path.basename(job_dir)
    return (case_name, job_times.get(case_name), job_start_end_times.get(case_name))


def main():
    """Runs FEM simulation jobs (serially or in batches of N with a process pool)."""
    import argparse
    parser = argparse.ArgumentParser(
        description="Run FEM simulation jobs. Use --serial to disable in-job parallelism (recommended for large batches to avoid memory/CPU overload). "
        "Otherwise runs in batches of --parallel-jobs with --cores-per-job per job."
    )
    parser.add_argument(
        "--serial",
        action="store_true",
        help="Disable per-job parallelism (element instantiation and stiffness/force computation). Use when running many jobs (e.g. 6×12) to avoid machine crashes from memory or CPU load.",
    )
    parser.add_argument(
        "--parallel-jobs",
        type=int,
        default=4,
        metavar="N",
        help="Number of jobs to run in parallel per batch (default: 4). Ignored if --serial.",
    )
    parser.add_argument(
        "--cores-per-job",
        type=int,
        default=2,
        metavar="C",
        help="Max processes per job for in-job parallelism when using parallel batches (default: 2). Ignored if --serial.",
    )
    args = parser.parse_args()

    force_serial = args.serial
    parallel_jobs = 1 if force_serial else args.parallel_jobs
    cores_per_job = args.cores_per_job

    log_file_path = os.path.join(fem_model_root, "run_job.log")
    logger = configure_logging(log_file_path)
    logger.info("🚀 Starting FEM Simulation Workflow")

    jobs_dir = os.path.join(fem_model_root, 'jobs')
    job_dirs = [d for d in glob.glob(os.path.join(jobs_dir, 'job_*')) if os.path.isdir(d)]

    if not job_dirs:
        logger.warning("⚠️ No job directories found.")
        return

    if force_serial:
        logger.info("🟢 Serial mode: in-job parallelism disabled (single process per job).")
    job_times = {}
    job_start_end_times = {}

    if parallel_jobs == 1:
        logger.info(f"🟢 Running {len(job_dirs)} jobs in serial.")
        for job_dir in job_dirs:
            case_name = os.path.basename(job_dir)
            try:
                job_results_dir = setup_job_results_directory(case_name)
            except Exception as e:
                logger.error(f"❌ Failed to create job results dir for {case_name}: {e}", exc_info=True)
                continue
            process_job(job_dir, job_results_dir, job_times, job_start_end_times, force_serial=force_serial)
    else:
        logger.info(f"🟢 Running {len(job_dirs)} jobs in batches of {parallel_jobs} (parallel_jobs={parallel_jobs}, cores_per_job={cores_per_job}).")
        batches = [job_dirs[i:i + parallel_jobs] for i in range(0, len(job_dirs), parallel_jobs)]
        with concurrent.futures.ProcessPoolExecutor(max_workers=parallel_jobs) as executor:
            for batch in batches:
                batch_results_dirs = []
                for job_dir in batch:
                    case_name = os.path.basename(job_dir)
                    try:
                        job_results_dir = setup_job_results_directory(case_name)
                        batch_results_dirs.append((job_dir, job_results_dir))
                    except Exception as e:
                        logger.error(f"❌ Failed to create job results dir for {case_name}: {e}", exc_info=True)
                if not batch_results_dirs:
                    continue
                futures = [
                    executor.submit(_run_one_job, job_dir, job_results_dir, force_serial, cores_per_job)
                    for job_dir, job_results_dir in batch_results_dirs
                ]
                for fut in concurrent.futures.as_completed(futures):
                    try:
                        case_name, times, start_end = fut.result()
                        if case_name and times is not None:
                            job_times[case_name] = times
                        if case_name and start_end is not None:
                            job_start_end_times[case_name] = start_end
                    except Exception as e:
                        logger.error(f"❌ Job failed: {e}", exc_info=True)

if __name__ == "__main__":
    main()