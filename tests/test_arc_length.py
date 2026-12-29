"""Crisfield arc length (``arc_length_step``) and the nonlinear buckling runner's arc-length path."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from onedfem.processing.common.nonlinear_equilibrium import ArcLengthSystem, arc_length_step  # noqa: E402


def _cubic(u):
    """``f(u) = u (u - 1)(u - 2) / 2``: limit points at ``u = 1 ∓ 1/√3``, ``f = ±1/(3√3)``."""
    return 0.5 * u * (u - 1.0) * (u - 2.0), 1.0 - 3.0 * u + 1.5 * u * u


def _trace(psi: float, radius: float, steps: int):
    def system(U, lam):
        f, df = _cubic(U[1])
        return ArcLengthSystem(K=np.array([[df]]), R=np.array([lam - f]), F_ref=np.array([1.0]), dofs=np.array([1]))

    U, lam, prev, out = np.zeros(2), 0.0, None, []
    for k in range(steps):
        r = arc_length_step(U_prev=U, load_factor_prev=lam, radius=radius, psi=psi, previous_increment=prev,
                            system=system, newton_tol=1e-12, newton_relative_tol=None, newton_tol_delta_u=1e-10,
                            newton_max_iter=20, load_increment_index=k + 1)
        assert r.converged
        dU, dlam = r.U_global - U, r.load_factor - lam
        assert float(dU @ dU) + psi ** 2 * dlam ** 2 == pytest.approx(radius ** 2, rel=1e-8)
        prev, U, lam = (dU, dlam), r.U_global, r.load_factor
        out.append((U[1], lam))
    return np.array(out)


@pytest.mark.parametrize("psi", [0.0, 1.0])
def test_arc_length_traces_both_limit_points_of_a_cubic(psi: float) -> None:
    path = _trace(psi, 0.05, 80)
    u, lam = path[:, 0], path[:, 1]
    assert np.abs(lam - _cubic(u)[0]).max() < 1e-12          # every point is in equilibrium
    assert np.all(np.diff(u) > 0.0)                          # it keeps going forward through both limits
    peak = 1.0 / (3.0 * np.sqrt(3.0))
    assert lam.max() > 0.95 * peak and lam.min() < -0.95 * peak
    assert u[-1] > 2.0 and lam[-1] > 0.0


def _frame_job(job: Path, nodes: np.ndarray, E: float, A: float, inertia: float, held: list, loaded: int,
               load: float, radius: float, steps: int) -> None:
    """A chain of corotational Euler-Bernoulli elements in the X-Z plane, ``load`` down at a node."""
    n, el = len(nodes), "CorotationalEulerBernoulliBeamElement3D"
    job.mkdir(parents=True)
    files = {
        "grid.txt": "[Grid]\n[node_id] [x] [y] [z]\n" + "".join(
            f"{i} {x:.15g} 0 {z:.15g}\n" for i, (x, z) in enumerate(nodes)),
        "element.txt": "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
                       "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
                       + "".join(f"{e} {e} {e + 1} {el} 3 3 3 0 0 3 2\n" for e in range(n - 1)),
        "material.txt": "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
                        + "".join(f"{e} {E:g} {E / 2.6:.12g} 0.3 1\n" for e in range(n - 1)),
        "section.txt": "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t]\n"
                       + "".join(f"{e} {A:g} {2 * inertia:g} {inertia:g} {inertia:g} {2 * inertia:g}\n"
                                 for e in range(n - 1)),
        "prescribed_displacement.txt": "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n" + "".join(
            f"{k} {i} {d} 0.0 displacement\n" for k, (i, d) in enumerate(held)),
        "point_load.txt": "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
                          f"{nodes[loaded][0]:.15g} 0 {nodes[loaded][1]:.15g} 0 0 {-load:g} 0 0 0\n",
        "simulation_settings.txt": "[Simulation]\n[Type]\nbuckling\n\n[Newton]\ntolerance = 1e-6\n"
                                   "relative_tolerance = 1e-9\nrelative_reference = external_force\nmax_iterations = 30\n"
                                   "tolerance_delta_u = 1e-8\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
                                   "[Buckling]\nenabled = true\nnonlinear_buckling = true\ncontinuation_method = arc_length\n"
                                   f"arc_length_radius = {radius:g}\nnum_increments = {steps}\n",
    }
    for name, text in files.items():
        (job / name).write_text(text, encoding="utf-8")


def _toggle_job(job: Path, n_half: int, radius: float, steps: int) -> None:
    """Williams' toggle frame: two clamped members, span 2 x 12.943 in, rise 0.386 in, apex load."""
    Lh, h, ne = 12.943, 0.386, 2 * n_half
    x = np.linspace(-Lh, Lh, ne + 1)
    held = [(n, d) for n in (0, ne) for d in ("UX", "UY", "UZ", "RX", "RY", "RZ")]
    _frame_job(job, np.column_stack([x, h * (1.0 - np.abs(x) / Lh)]), 10.3e6, 0.183, 9.0e-4, held, n_half, 100.0,
               radius, steps)


@pytest.mark.integration
def test_arc_length_job_passes_the_limit_point_of_a_toggle(tmp_path: Path) -> None:
    from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory

    n_half = 4
    _toggle_job(tmp_path / "toggle", n_half, 0.1, 40)
    res = Path(setup_job_results_directory("pytest_arc_length_toggle"))
    process_job(str(tmp_path / "toggle"), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    summary = json.loads((res / "diagnostics" / "nonlinear_buckling_summary.json").read_text(encoding="utf-8"))
    assert summary["stop_reason"] == "load_factor_reached"
    d = np.loadtxt(res / "primary_results" / "nonlinear_buckling_results" / "continuation_displacements.csv",
                   delimiter=",", skiprows=1)
    lam, w = d[:, 1], d[:, 2 + 6 * n_half + 2]
    assert np.all(np.diff(w) < 0.0)                     # the apex keeps moving down
    k = int(np.argmax(lam[w > -0.386]))                 # the limit point lies above the chord
    assert 100.0 * lam[k] == pytest.approx(33.8, rel=0.03)
    assert lam[k + 1:].min() < lam[k] and lam[-1] >= 1.0


def _rod_path(rod, points: np.ndarray, size: float, parts: int = 1) -> np.ndarray:
    """The load and loaded-point displacements ``(P, u, w)`` of ``rod``, one row for each row ``(u, w)`` of
    ``points``: where the rod's path crosses the line through the point, square to the path. ``parts``
    splits each step, for Newton's sake."""
    z, step, out = np.zeros(4), np.zeros(4), [np.zeros(3)]
    for a, b in zip(points[:-1] / size, points[1:] / size):
        t = (b - a) / np.linalg.norm(b - a)
        for k in range(1, parts + 1):
            def residual(v, target=a + (b - a) * k / parts):
                r, p = rod(v)
                return np.append(r, t @ (p - target))

            new = fsolve(residual, z + step, xtol=1e-10)
            assert np.abs(residual(new)).max() < 1e-7
            z, step = new, new - z
        out.append(np.array([z[3], *(rod(z)[1] * size)]))
    return np.array(out)


ARCH = dict(R=100.0, E=1.0e6, A=2.29, I=1.0, half=np.radians(107.5))


def _arch_rod(u: np.ndarray):
    """The deep arch as an extensible Kirchhoff rod from its hinge to its clamp.

    ``u = (H, V, th, P)``: force on the rod's cut at the hinge and load, in units of ``EI / R^2``, and the
    rotation at the hinge. Returns the far end's distance from its clamp and its rotation (all zero in
    equilibrium), and the crown's sideways and downward displacement."""
    R, EA, EI, half = ARCH["R"], ARCH["E"] * ARCH["A"], ARCH["E"] * ARCH["I"], ARCH["half"]
    unit = EI / R ** 2
    ends = np.array([[-R * np.sin(half), R * np.cos(half)], [R * np.sin(half), R * np.cos(half)]])
    y, point = np.array([*ends[0], u[2], 0.0]), None
    n = np.array([u[0], u[1]]) * unit
    for start in (-half, 0.0):
        def rates(s, y, start=start):
            angle = y[2] - (start + s / R)
            c, q = np.cos(angle), np.sin(angle)
            stretch = 1.0 + (n[0] * c + n[1] * q) / EA
            return [stretch * c, stretch * q, y[3] / EI, stretch * (n[0] * q - n[1] * c)]

        y = solve_ivp(rates, (0.0, R * half), y, rtol=1e-9, atol=1e-10, method="DOP853").y[:, -1]
        if point is None:
            point, n = (y[0], R - y[1]), n + [0.0, u[3] * unit]
    return np.array([*((y[:2] - ends[1]) / R), y[2]]), np.array(point) / R


@pytest.mark.slow
@pytest.mark.integration
def test_arc_length_job_takes_a_deep_arch_to_its_limit_load(tmp_path: Path) -> None:
    """The clamped-hinged arch of 215 degrees under a load at its crown.

    Published study: the rod's limit load against DaDeppo and Schmidt (1975), 8.97 EI / R^2, within
    0.1 %: they give three digits.
    Equations: the job's path against the rod's, up to and just past the limit. Within 2.5 % of the limit
    load on 80 straight elements, which is above the bending mesh limit (the product of EL-013 is about 1)
    and gives 1 % at the limit; 120 elements give 0.2 %, at twice the time."""
    from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory

    n, R, P = 80, ARCH["R"], 1500.0
    angle = np.linspace(-ARCH["half"], ARCH["half"], n + 1)
    held = [(i, d) for i in range(n + 1) for d in ("UY", "RX", "RZ")]
    held += [(i, d) for i in (0, n) for d in ("UX", "UZ")] + [(n, "RY")]
    _frame_job(tmp_path / "arch", R * np.column_stack([np.sin(angle), np.cos(angle)]), ARCH["E"], ARCH["A"], ARCH["I"],
               held, n // 2, P, 110.0, 12)
    res = Path(setup_job_results_directory("pytest_arc_length_arch"))
    process_job(str(tmp_path / "arch"), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    d = np.loadtxt(res / "primary_results" / "nonlinear_buckling_results" / "continuation_displacements.csv",
                   delimiter=",", skiprows=1)
    load, side, down = P * d[:, 1], d[:, 2 + 3 * n], -d[:, 2 + 3 * n + 2]
    assert load[-1] < load[-2] == load.max()                              # the last step is past the limit

    rod = _rod_path(_arch_rod, np.column_stack([side, down]), R, parts=3)
    unit = ARCH["E"] * ARCH["I"] / R ** 2
    assert np.abs(load / unit - rod[:, 0]).max() < 0.025 * 8.97
    fine = np.column_stack([np.linspace(side[-2], side[-1], 9), np.linspace(down[-2], down[-1], 9)])
    path = _rod_path(_arch_rod, np.vstack([np.column_stack([side, down])[:-1], fine[1:]]), R, parts=3)
    k = int(np.argmax(path[:, 0]))
    a, b, c = np.polyfit([-1.0, 0.0, 1.0], path[k - 1:k + 2, 0], 2)
    assert c - b * b / (4.0 * a) == pytest.approx(8.97, rel=1e-3)


LEE = dict(L=120.0, E=720.0, A=6.0, I=2.0)       # cm, kN; the load is L/5 from the corner


def _lee_rod(u: np.ndarray):
    """Lee's frame as an extensible Kirchhoff rod, integrated from the lower hinge.

    ``u = (H, V, th, P)``: force on the rod's cut at the hinge, rotation there and the load. Returns the
    end's distance from its hinge and its moment (all zero in equilibrium), and the loaded point's
    sideways and downward displacement."""
    L, EA, EI = LEE["L"], LEE["E"] * LEE["A"], LEE["E"] * LEE["I"]
    y, point = np.array([0.0, 0.0, u[2], 0.0]), None
    n = np.array([u[0], u[1]])
    for length, angle in ((L, np.pi / 2), (L / 5, 0.0), (4 * L / 5, 0.0)):
        def rates(_, y, angle=angle):
            c, s = np.cos(angle + y[2]), np.sin(angle + y[2])
            stretch = 1.0 + (n[0] * c + n[1] * s) / EA
            return [stretch * c, stretch * s, y[3] / EI, stretch * (n[0] * s - n[1] * c)]

        y = solve_ivp(rates, (0.0, length), y, rtol=1e-9, atol=1e-10, method="DOP853").y[:, -1]
        if length == L / 5:
            point, n = (y[0] - L / 5, L - y[1]), n + [0.0, u[3]]
    return np.array([(y[0] - L) / L, (y[1] - L) / L, y[3] / (EI / L)]), np.array(point) / L


@pytest.mark.slow
@pytest.mark.integration
def test_arc_length_job_follows_lees_frame_through_snap_back(tmp_path: Path) -> None:
    """Lee's frame: two hinged members at a right angle, whose loaded point springs back (EL-010).

    Equations: the whole path against the rod solution above, within 1 % of the limit load and 0.2 %
    of a member's length. The elements' cubic bending field converges at fourth order: the limit load
    is 2.7 % high with 2 elements in L/5 and 0.11 % with the 4 used here.
    Published study: the limit load against Shaukat et al. (2023), Table for pinned ends, 0.0185216
    to 0.0185537 N from four of its five methods (the fifth, OmSh, is 10 % higher), on a frame whose
    loads are 1/100 of these. Tolerance 0.5 %: the mesh error and the 0.2 % spread of the four."""
    from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory

    m, L, P = 4, LEE["L"], 4.0
    s = np.linspace(0.0, L, 5 * m + 1)
    nodes = np.vstack([np.column_stack([0 * s, s]), np.column_stack([s, 0 * s + L])[1:]])
    held = [(i, d) for i in range(len(nodes)) for d in ("UY", "RX", "RZ")]
    held += [(i, d) for i in (0, len(nodes) - 1) for d in ("UX", "UZ")]
    _frame_job(tmp_path / "lee", nodes, LEE["E"], LEE["A"], LEE["I"], held, 6 * m, P, 15.0, 55)
    res = Path(setup_job_results_directory("pytest_arc_length_lee"))
    process_job(str(tmp_path / "lee"), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    d = np.loadtxt(res / "primary_results" / "nonlinear_buckling_results" / "continuation_displacements.csv",
                   delimiter=",", skiprows=1)
    load, side, down = P * d[:, 1], d[:, 2 + 36 * m], -d[:, 2 + 36 * m + 2]
    peak = int(np.argmax(np.diff(load) < 0.0))
    low = peak + int(np.argmax(np.diff(load[peak:]) > 0.0))
    assert load[low] < 0.0 and load[-1] > load[low]                       # through both limit loads
    assert down[peak:low].max() > down[low] and np.diff(down[peak:low]).min() < 0.0   # the point springs back
    assert load[peak] == pytest.approx(1.85, rel=5e-3)

    rod = _rod_path(_lee_rod, np.column_stack([side, down]), L)
    assert np.abs(load - rod[:, 0]).max() < 0.01 * rod[:, 0].max()
    assert np.hypot(side - rod[:, 1], down - rod[:, 2]).max() < 0.002 * L
