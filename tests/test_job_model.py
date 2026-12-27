"""``load_job``, ``JobModel.build`` and ``BuiltJob.with_loads`` (workflow_orchestrator/job_model.py)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

import onedfem

JobBuildError, LinearStaticSimulationRunner, load_job = (onedfem.JobBuildError, onedfem.LinearStaticSimulationRunner,
                                                         onedfem.load_job)

L, N_EL = 2.0, 4
E, I_Z = 2.1e11, 2.08769e-06
P = -1000.0


def _write_cantilever(job_dir: Path, element_type: str = "LinearEulerBernoulliBeamElement3D",
                      settings: str = "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\n") -> Path:
    """A cantilever along x, clamped at node 0, with a tip load ``P`` in y."""
    job_dir.mkdir(parents=True, exist_ok=True)
    nodes = "\n".join(f"{i}  {L * i / N_EL:.6f}  0.0  0.0" for i in range(N_EL + 1))
    (job_dir / "grid.txt").write_text(f"[Grid]\n[node_id] [x] [y] [z]\n{nodes}\n", encoding="utf-8")
    rows = "\n".join(f"{e}  {e}  {e + 1}  {element_type}  3  3  3  0  0  3  2" for e in range(N_EL))
    (job_dir / "element.txt").write_text(
        "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
        f"[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n{rows}\n", encoding="utf-8")
    mats = "\n".join(f"{e}  {E}  8.1e10  0.3  7850" for e in range(N_EL))
    (job_dir / "material.txt").write_text(f"[Material]\n[element_id] [E] [G] [nu] [rho]\n{mats}\n", encoding="utf-8")
    secs = "\n".join(f"{e}  0.00131  0.0  3.234e-07  {I_Z}  2.60673e-08  0.8333333333333334  0.0015936564885496184"
                     for e in range(N_EL))
    (job_dir / "section.txt").write_text(
        f"[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n{secs}\n", encoding="utf-8")
    curv = "\n".join(f"{e} 0.0 0.0 0.0" for e in range(N_EL))
    (job_dir / "precurvature.txt").write_text(
        f"[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n{curv}\n", encoding="utf-8")
    held = "\n".join(f"{k}  0  {d}  0.0  displacement" for k, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ")))
    (job_dir / "prescribed_displacement.txt").write_text(
        f"[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n{held}\n", encoding="utf-8")
    (job_dir / "point_load.txt").write_text(_point_load(P), encoding="utf-8")
    (job_dir / "simulation_settings.txt").write_text(settings, encoding="utf-8")
    return job_dir


def _point_load(p: float) -> str:
    return ("[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
            f"{L:.6f} 0.0 0.0 0.0 {p} 0.0 0.0 0.0 0.0\n")


def _tip_uy(model, built, name: str) -> float:
    runner = LinearStaticSimulationRunner(**built.static_runner_inputs(job_name=name))
    runner.prescribed_displacements = model.prescribed_displacements
    U = np.asarray(runner.solve_linear_system_only()).ravel()
    dpn = U.size // (N_EL + 1)
    return float(U[N_EL * dpn + 1])


@pytest.fixture
def model(tmp_path):
    return load_job(str(_write_cantilever(tmp_path / "job")), str(tmp_path / "work"))


def test_load_job_reads_what_process_job_reads(model, tmp_path):
    assert list(model.element["ids"]) == list(range(N_EL))
    assert "winkler_curvature" in model.element and "_warping_config" in model.element
    assert model.point_loads.shape[0] == 1 and model.point_loads[0, 4] == P
    assert model.distributed_loads.size == 0
    assert model.follower_load_rows is None
    assert model.settings["type"] == "static"
    np.testing.assert_array_equal(model.prescribed_displacements["global_dof"], np.arange(6))
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "logs"):
        assert (tmp_path / "work" / sub).is_dir()


def test_build_solves_the_cantilever(model):
    built = model.build()
    assert len(built.elements) == len(built.element_objects) == len(built.force_objects) == N_EL
    assert built.mass_objects is None
    assert _tip_uy(model, built, "tip") == pytest.approx(P * L ** 3 / (3 * E * I_Z), rel=1e-9)


def test_with_loads_reuses_the_stiffness_and_gives_new_forces(model, tmp_path):
    built = model.build(mass=True)
    twice = model.point_loads.copy()
    twice[:, 4] *= 2.0
    case = built.with_loads(point_loads=twice, work_dir=str(tmp_path / "case"))
    assert case.element_objects is built.element_objects and case.mass_objects is built.mass_objects
    assert case.force_objects is not built.force_objects
    assert (tmp_path / "case" / "element_force_vectors").is_dir()
    assert _tip_uy(model, case, "twice") == pytest.approx(2.0 * _tip_uy(model, built, "once"), rel=1e-12)
    fresh = model.build(point_loads=twice)                       # the same as building again
    for a, b in zip(case.element_objects, fresh.element_objects):
        np.testing.assert_array_equal(a.K_e, b.K_e)
    for a, b in zip(case.force_objects, fresh.force_objects):
        np.testing.assert_array_equal(a.F_e, b.F_e)


def test_none_is_the_jobs_own_load_and_empty_is_none(model):
    built = model.build(point_loads=np.empty((0, model.point_loads.shape[1])))
    assert _tip_uy(model, built, "none") == 0.0
    back = built.with_loads()                                    # None: the job's own, not this build's
    assert back.point_loads is model.point_loads
    assert _tip_uy(model, back, "own") == pytest.approx(P * L ** 3 / (3 * E * I_Z), rel=1e-9)


def test_mass_objects_on_request(model):
    built = model.build(mass=True)
    assert len(built.mass_objects) == N_EL and all(m.M_e.shape == built.element_objects[0].K_e.shape
                                                    for m in built.mass_objects)


def test_an_element_that_cannot_be_built_is_an_error(model, monkeypatch):
    from onedfem.pre_processing.element_library import ElementFactory

    real = ElementFactory.create_elements_batch

    def one_missing(self, **kw):
        made = list(real(self, **kw))
        made[2] = None
        return made

    monkeypatch.setattr(ElementFactory, "create_elements_batch", one_missing)
    with pytest.raises(JobBuildError, match=r"element\(s\) \[2\]"):
        model.build()


def test_with_loads_refuses_a_stiffness_that_follows_the_load(tmp_path):
    nonlinear = ("[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-8\nmax_iterations = 20\n"
                 "load_steps = 1\n")
    job = _write_cantilever(tmp_path / "job", element_type="CorotationalTimoshenkoBeamElement3D", settings=nonlinear)
    model = load_job(str(job), str(tmp_path / "work"))
    assert model.settings.get("_resolved_static_kind") == "nonlinear"
    built = model.build()
    with pytest.raises(ValueError, match="nonlinear static"):
        built.with_loads(point_loads=model.point_loads)


def test_the_front_door_offers_them():
    for name in ("load_job", "JobModel", "BuiltJob", "JobBuildError"):
        assert name in onedfem.__all__ and getattr(onedfem, name) is not None
