"""Turning and moving a whole model must not change its answer, for every beam element that takes
tilted elements (numerics; reference: the same model, moved).

The model mixes elements that lie along global X, away from ``x = 0``, with one tilted element. The
moved copy is turned by 25 degrees about Y, so that every element is tilted. The two take different
paths through the code: bugs EL-010, EL-012 and PP-006 gave an element along X the global ``x`` of
its second node as its length, and only on a mesh that also has a tilted, twisted or curved element.
A second model is straight, with a twist that starts partway along, as on many blades.

The tolerance, 1e-8 of the largest value, leaves room for the round-off of the solvers and Newton's
stopping rule; the exact difference is zero.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

from onedfem.pre_processing.element_library.element_factory import ElementFactory

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_nonlinear_beams_shared as shared  # noqa: E402

NODES = np.array([[1.0, 0.0, 0.0], [1.3, 0.0, 0.0], [1.6, 0.0, 0.0], [1.9, 0.0, 0.05]])
STRAIGHT = NODES * [1.0, 0.0, 0.0]
TWIST = "[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n0 0 0 0\n1 0 0 0\n2 0.5 0 0\n"      # rad/m, last element
SHIFT, DEGREES, TOL = np.array([3.0, 0.5, -2.0]), 25.0, 1e-8
GEBT = "GEBTUnshearableBeamElement3D"             # refuses tilted elements (EL-011): its own test below
BEAMS = sorted(set(ElementFactory.types_with("supports_element_frame")) - {GEBT})
LINEAR = [b for b in BEAMS if b.startswith("Linear")]
NONLINEAR = [b for b in BEAMS if b not in LINEAR]
SOLVER = "[Solver]\ntype = direct\ntolerance = 1e-12\n"
STATIC = "[Simulation]\n[Type]\nstatic\n\n" + SOLVER
EIGEN = "[Simulation]\n[Type]\neigen\n\n[Eigen]\nnum_modes = 4\n\n" + SOLVER


def _turn(degrees: float) -> np.ndarray:
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    return np.array([[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]])


def _row(*values) -> str:
    return " ".join(f"{v:.15g}" for v in values) + "\n"


def _run(root: Path, element: str, load: str, moved: bool, settings=None, force=(0.3, 1.0, 1.0), extra=None, twisted=False):
    """The results folder of one job, and the turn that takes its vectors back to the first model's axes."""
    from onedfem.workflow_orchestrator.run_job import process_job

    R, shift = (_turn(DEGREES), SHIFT) if moved else (np.eye(3), np.zeros(3))
    nodes = (STRAIGHT if twisted else NODES) @ R.T + shift
    kind = shared._section_kind(element)
    job, res = root / "job", root / "results"
    n_el, shared.N_EL = shared.N_EL, len(NODES) - 1
    try:
        shared._write(job, element, kind, 0.0, 1.0, 1)
    finally:
        shared.N_EL = n_el
    (job / "grid.txt").write_text("[Grid]\n[node_id] [x] [y] [z]\n" + "".join(
        f"{i} " + _row(*p) for i, p in enumerate(nodes)), encoding="utf-8")
    F = R @ np.asarray(force) * 2e-3 * shared.E * shared._inertia(kind)
    head = "[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
    point = _row(*nodes[-1], *F, 0, 0, 0)
    (job / "point_load.txt").write_text("[Point load]\n" + head + point * (load == "point"), encoding="utf-8")
    if load == "distributed":                    # uniform, sampled along global X on both sides of the beam
        (job / "distributed_load.txt").write_text("[Distributed load]\n" + head + "".join(
            _row(x, 0, 0, *F, 0, 0, 0) for x in (-50.0, 0.0, 50.0)), encoding="utf-8")
    if load == "follower":
        (job / "follower_load.txt").write_text("[Follower load]\n" + head + point, encoding="utf-8")
    if twisted:
        (job / "precurvature.txt").write_text(TWIST, encoding="utf-8")
    if settings is not None:
        text = settings if isinstance(settings, str) else settings(R, shift)
        (job / "simulation_settings.txt").write_text(text, encoding="utf-8")
    for name, text in (extra(R, shift) if extra else {}).items():
        (job / name).write_text(text, encoding="utf-8")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    assert not (res / "logs" / "traceback.log").is_file(), (res / "logs" / "traceback.log").read_text()[-800:]
    return res, R


def _displacements(res: Path, R: np.ndarray) -> np.ndarray:
    U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1)[:, 1]
    U = U.reshape(len(NODES), -1)
    return np.hstack([U[:, :3] @ R, U[:, 3:6] @ R, U[:, 6:]])


def _same(a: np.ndarray, b: np.ndarray, tol: float = TOL) -> None:
    assert np.abs(b).max() > 0.0
    np.testing.assert_allclose(a, b, rtol=0, atol=tol * np.abs(b).max())


def _rotation(R, shift):
    axis, origin = R @ [0.0, 0.6, 0.8], shift + R @ [0.2, 0.1, 0.0]
    return (EIGEN + "\n[Rotation]\naxis = " + ", ".join(f"{v:.15g}" for v in axis)
            + "\norigin = " + ", ".join(f"{v:.15g}" for v in origin) + "\nomega = 40\n")


def _hydrostatic(R, shift):
    g = R @ [3.0, 2.0, -9.0]
    return (EIGEN + "\n[Hydrostatic]\ngravity = " + ", ".join(f"{v:.15g}" for v in g)
            + "\nbuoyancy_per_length = 3.0\ncentre = 0.02, 0.01\n")


ADDED_MASS = EIGEN + "\n[AddedMass]\nmodel = strip_heave\nmass_per_length = 0.05\nmidchord = 0.01, 0.03\n"
STEPS = 10
TRANSIENT = ("[Simulation]\n[Type]\ntransient\n\n" + SOLVER + "\n[Newton]\ntolerance = 1e-9\nrelative_tolerance = 1e-10\n"
             "max_iterations = 30\n\n[Transient]\nenabled = true\ntime_step = 0.002\n" + f"end_time = {0.002 * STEPS}\n")
HARMONIC = ("[Simulation]\n[Type]\nharmonic\n\n" + SOLVER + "\n[Harmonic]\nenabled = true\nfrequency_min_hz = 10\n"
            "frequency_max_hz = 30\nnum_frequency_points = 3\n")
BUCKLING = "[Simulation]\n[Type]\nbuckling\n\n" + SOLVER + "\n[Buckling]\nnum_modes = 3\n"


@pytest.mark.parametrize("load", ["point", "distributed"])
@pytest.mark.parametrize("element", LINEAR)
@pytest.mark.parametrize("twisted", [False, True], ids=["tilted", "twisted"])
def test_static(tmp_path, element, load, twisted):
    first, moved = (_displacements(*_run(tmp_path / str(m), element, load, m, STATIC, twisted=twisted))
                    for m in (False, True))
    _same(first, moved)


@pytest.mark.parametrize("load", ["point", "distributed", "follower"])
@pytest.mark.parametrize("element", NONLINEAR)
@pytest.mark.parametrize("twisted", [False, True], ids=["tilted", "twisted"])
def test_nonlinear_static(tmp_path, element, load, twisted):
    first, moved = (_displacements(*_run(tmp_path / str(m), element, load, m, twisted=twisted)) for m in (False, True))
    _same(first, moved)


@pytest.mark.parametrize("settings", [EIGEN, ADDED_MASS, _rotation, _hydrostatic],
                         ids=["mass", "added mass", "rotation", "weight and buoyancy"])
@pytest.mark.parametrize("element", LINEAR)
def test_frequencies(tmp_path, element, settings):
    first, moved = (np.loadtxt(_run(tmp_path / str(m), element, "none", m, settings)[0]
                               / "primary_results" / "modal_results" / "job_frequencies.txt") for m in (False, True))
    _same(first, moved)


def _histories(U: np.ndarray, R: np.ndarray, count: int) -> np.ndarray:
    """Displacements ``(count times or frequencies, nodes, dofs)``; fails if the job stopped early."""
    U = U.reshape(count, len(NODES), -1)
    return np.concatenate([U[..., :3] @ R, U[..., 3:6] @ R, U[..., 6:]], axis=-1)


@pytest.mark.parametrize("element", BEAMS)
@pytest.mark.parametrize("twisted", [False, True], ids=["tilted", "twisted"])
def test_transient(tmp_path, element, twisted):
    """A load put on at once; nonlinear elements with Newton at every step. The tolerance, 2e-6, is that of
    the file, which holds 7 digits: 5e-7 for each value, and a turned value is a sum of up to three."""
    settings = TRANSIENT + "nonlinear = true\nscheme = hht\nhht_alpha = -0.05\n" * (element in NONLINEAR)

    def run(moved):
        res, R = _run(tmp_path / str(moved), element, "point", moved, settings, twisted=twisted)
        return _histories(np.loadtxt(next(res.rglob("*_displacements.txt"))), R, STEPS + 1)

    first, moved = run(False), run(True)
    _same(first, moved, 2e-6)


@pytest.mark.parametrize("element", LINEAR)
@pytest.mark.parametrize("twisted", [False, True], ids=["tilted", "twisted"])
def test_harmonic(tmp_path, element, twisted):
    def run(moved):
        res, R = _run(tmp_path / str(moved), element, "point", moved, HARMONIC, twisted=twisted)
        return _histories(np.loadtxt(next(res.rglob("*_displacement_real.txt"))).T, R, 3)   # a row per dof

    first, moved = run(False), run(True)
    _same(first, moved, 1e-7)                      # the file holds 9 digits; the rest is round-off


@pytest.mark.parametrize("element", LINEAR)
def test_buckling_loads(tmp_path, element):
    first, moved = (np.loadtxt(_run(tmp_path / str(m), element, "point", m, BUCKLING, force=(-1.0, 0.0, 0.0))[0]
                               / "primary_results" / "modal_results" / "job_buckling_load_factors.txt")
                    for m in (False, True))
    _same(first, moved)


@pytest.mark.parametrize("element", LINEAR)
def test_wall_loads(tmp_path, element):
    if shared._section_kind(element) != "walls":
        pytest.skip("wall loads need a section of walls")

    def load(R, shift):
        return {"wall_load.txt": "[Wall_Load]\n[element_id] [wall_id] [p_x] [p_s] [p_n]\n"
                + "".join(f"{e} 1 0.0 5.0 -20.0\n" for e in range(len(NODES) - 1))}

    first, moved = (_displacements(*_run(tmp_path / str(m), element, "none", m, STATIC, extra=load))
                    for m in (False, True))
    _same(first, moved)


@pytest.mark.parametrize("element", LINEAR + ElementFactory.types_with("supports_rotated_frame"))
def test_a_distributed_load_adds_up_to_load_times_length(tmp_path, element):
    """EL-012: the nodal loads of a uniform load, against the load per length times the beam's length."""
    held = [(0, d) for d in ("UX", "UY", "UZ", "RX", "RY", "RZ")]
    if element not in LINEAR:                    # bars have no bending stiffness: the chain needs holding
        held += [(n, d) for n in range(1, len(NODES)) for d in ("UY", "UZ", "RX", "RY", "RZ")]

    def supports(R, shift):
        return {} if element in LINEAR else {
            "prescribed_displacement.txt": "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n" + "".join(
                f"{i} {n} {d} 0.0 displacement\n" for i, (n, d) in enumerate(held))}

    res, _ = _run(tmp_path, element, "distributed", False, STATIC, extra=supports)
    F = np.loadtxt(next((res / "primary_results").rglob("F_global.csv")), delimiter=",", skiprows=1)[:, 1]
    q = np.array([0.3, 1.0, 1.0]) * 2e-3 * shared.E * shared._inertia(shared._section_kind(element))
    length = np.linalg.norm(np.diff(NODES, axis=0), axis=1).sum()
    np.testing.assert_allclose(F.reshape(len(NODES), -1)[:, :3].sum(axis=0), q * length, rtol=1e-10)


@pytest.mark.parametrize("twisted", [False, True], ids=["tilted", "twisted"])
@pytest.mark.parametrize("element", BEAMS)
def test_positions_of_the_gauss_points(tmp_path, element, twisted):
    """PP-006: the positions in the results, against the points of the straight lines between the nodes."""
    res, _ = _run(tmp_path, element, "point", False, STATIC if element in LINEAR else None, twisted=twisted)
    nodes = STRAIGHT if twisted else NODES
    rows = np.loadtxt(res / "secondary_results" / "gaussian" / "gauss_points.csv", delimiter=",", skiprows=1)
    e, t = rows[:, 0].astype(int), 0.5 * (rows[:, 2] + 1.0)[:, None]
    np.testing.assert_allclose(rows[:, 4:7], (1 - t) * nodes[e] + t * nodes[e + 1], rtol=0, atol=1e-12)


def test_wall_stresses_at_a_station(tmp_path):
    """PP-006: a stress asked for at a position comes from the element there."""
    point = 0.3 * NODES[2] + 0.7 * NODES[1]                      # in the second element

    def station(R, shift):
        return {"stress_stations.txt": "[Stress_Station]\n[x] [y] [z]\n" + _row(*(R @ point + shift))}

    rows = []
    for m in (False, True):
        res, _ = _run(tmp_path / str(m), "LinearBenscoterBeamElement3D", "point", m, STATIC, extra=station)
        rows.append(np.genfromtxt(res / "secondary_results" / "wall_stresses" / "wall_stresses.csv", delimiter=",",
                                  skip_header=1))
    assert set(rows[0][:, 0]) == {1.0} == set(rows[1][:, 0])
    _same(rows[0][:, 6:12], rows[1][:, 6:12])                    # the wall forces and moments


def test_unshearable_gebt_refuses_a_tilted_beam_and_bends_a_twisted_one_right(tmp_path):
    """EL-011: it solved a tilted beam as if it lay along X. Along X, a tiny load gives the linear answer,
    also on a beam with twist (numerics; the tolerance is that of ``test_nonlinear_beams_shared``)."""
    with pytest.raises(AssertionError, match="does not lie along global"):       # the job's traceback
        _run(tmp_path / "tilted", GEBT, "point", False)
    across = (0.0, 1.0, 1.0)                     # an axial force would stiffen the nonlinear beam by 2e-4
    got = _displacements(*_run(tmp_path / "twisted", GEBT, "point", False, force=across, twisted=True))
    linear = _displacements(*_run(tmp_path / "linear", "LinearEulerBernoulliBeamElement3D", "point", False, STATIC,
                                  force=across, twisted=True))
    np.testing.assert_allclose(got[-1, [1, 2, 4, 5]], linear[-1, [1, 2, 4, 5]], rtol=1e-4)
