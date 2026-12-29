"""Validation: the Princeton beam, a slender bar bent far in both planes, against its measurements.

Measurements: E. H. Dowell, J. J. Traybar, "An experimental study of the nonlinear stiffness of a rotor
blade undergoing flap, lag and twist deformations" (addendum), NASA CR-137969, 1975,
https://ntrs.nasa.gov/citations/19770003067, Table I, tip station. A 7075 aluminium bar, 20 x 1/2 x 1/8 in,
is clamped at one end with its width turned by ``theta`` from the vertical, and a weight hangs from the tip.

Nothing is fitted: the model has the nominal dimensions and handbook constants for 7075 (E = 71.7 GPa,
nu = 0.33). The weight of the bar (0.13 lb) is left out, as the readings start from the bar under its own
weight. ``docs/v/V21_princeton_beam.md`` gives the results and explains the tolerances.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

IN, LB = 0.0254, 4.4482216
L, WIDTH, THICK, E, NU = 20 * IN, 0.5 * IN, 0.125 * IN, 71.7e9, 0.33
N = 40

# (theta in degrees, load in lb): readings at +theta and at -theta of the tip's sideways (X) and downward (Z)
# travel in inches, and the twist in degrees from the reference rod's arc tangent and arc cosine. Signs at -theta are
# turned to those at +theta. The second reading at 0 is the one at 180. None: not measured.
READINGS = {
    (0, 1.0): [(None, 0.211, None, None)],
    (0, 2.0): [(None, 0.418, None, None)],
    (0, 3.0): [(None, 0.631, None, None), (None, 0.646, None, None)],
    (0, 4.0): [(None, 0.841, None, None)],
    (15, 1.0): [(0.71, 0.400, 0.1094, 0.2582), (0.72, 0.406, 0.0024, 0.0359)],
    (15, 2.0): [(1.50, 0.817, 1.6410, 1.0780), (1.47, 0.837, 1.1446, 0.5657)],
    (15, 3.0): [(2.24, 1.259, 2.3908, 2.4137), (2.30, 1.289, 2.1968, 2.2199)],
    (15, 4.0): [(3.13, 1.754, 3.9940, 3.9542), (3.11, 1.796, 3.4526, 3.8808)],
    (30, 1.0): [(1.22, 0.936, 0.4028, 0.2865), (1.26, 0.951, 0.2509, 0.6606)],
    (30, 2.0): [(2.43, 1.893, 1.6828, 1.7203), (2.48, 1.909, 1.2960, 1.4916)],
    (30, 3.0): [(3.68, 2.862, 3.6308, 3.7075), (3.64, 2.902, 3.2471, 3.4798)],
    (30, 4.0): [(4.73, 3.853, 5.8569, 5.7273), (4.71, 3.900, 5.6334, 6.1844)],
    (45, 1.0): [(1.42, 1.652, 0.6378, 0.5924), (1.32, 1.661, 0.3658, 0.3224)],
    (45, 2.0): [(2.72, 3.234, 1.8583, 1.7859), (2.80, 3.270, 1.8583, 1.6601)],
    (45, 3.0): [(3.89, 4.731, 3.7187, 3.6484), (3.88, 4.773, 3.6141, 3.5693)],
    (60, 1.0): [(1.20, 2.356, 0.4267, 0.4409), (1.18, 2.358, 0.2512, 0.3959)],
    (60, 1.5): [(1.77, 3.474, 0.8956, 0.9346), (1.79, 3.479, 0.6188, 0.8777)],
    (60, 2.0): [(2.30, 4.516, 1.4864, 1.4042), (2.28, 4.526, 1.3466, 1.5202)],
    (75, 0.5): [(0.35, 1.454, -0.0005, 0.0791), (0.40, 1.454, 0.0895, 0.1481)],
    (75, 1.0): [(0.71, 2.846, 0.2586, 0.3557), (0.60, 2.883, 0.1913, 0.2567)],
    (75, 1.5): [(1.03, 4.190, 0.5293, 0.5925), (1.02, 4.204, 0.5117, 0.5724)],
    (90, 0.5): [(None, 1.560, None, None), (None, 1.569, None, None)],
    (90, 1.0): [(None, 3.048, None, None), (None, 3.065, None, None)],
    (90, 1.5): [(None, 4.453, None, None), (None, 4.449, None, None)],
}
FAST = [(30, 4.0), (45, 3.0), (60, 2.0)]


def measured(theta: float, load: float):
    """Mean flap (across the 1/8 in) and edge deflection in inches, and twist in degrees (or None)."""
    c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
    rows = [(x or 0.0, z, *t) for x, z, *t in READINGS[(theta, load)]]
    flap = np.mean([x * c + z * s for x, z, *_ in rows])
    edge = np.mean([z * c - x * s for x, z, *_ in rows])
    twist = None if rows[0][2] is None else np.mean([t for r in rows for t in r[2:]])
    return flap, edge, twist


def computed(root: Path, theta: float, load: float):
    """The same three from a job of corotational Timoshenko beams, the width along ``z``."""
    from onedfem.workflow_orchestrator.run_job import process_job

    b, t, G = WIDTH, THICK, E / 2 / (1 + NU)
    iy, iz = t * b ** 3 / 12, b * t ** 3 / 12
    jt = b * t ** 3 * (1 / 3 - 0.21 * t / b * (1 - (t / b) ** 4 / 12))       # rectangle, Roark
    job, res, each = root / "job", root / "results", range(N)
    job.mkdir()

    def put(name: str, head: str, rows) -> None:
        (job / name).write_text(head + "\n" + "\n".join(rows) + "\n", encoding="utf-8")

    put("grid.txt", "[Grid]\n[node_id] [x] [y] [z]", [f"{i} {i * L / N:.12g} 0 0" for i in range(N + 1)])
    put("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
        "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]",
        [f"{e} {e} {e + 1} CorotationalTimoshenkoBeamElement3D 3 3 3 3 3 3 3" for e in each])
    put("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]", [f"{e} {E:g} {G:.12g} {NU} 2800" for e in each])
    put("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t]",
        [f"{e} {b * t:.12g} {iy + iz:.12g} {iy:.12g} {iz:.12g} {jt:.12g}" for e in each])
    c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
    put("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]",
        [f"{L:.12g} 0 0 0 {load * LB * s:.12g} {load * LB * c:.12g} 0 0 0"])
    put("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]",
        [f"{i} 0 {d} 0.0 displacement" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))])
    put("simulation_settings.txt", "[Simulation]\n[Type]\nstatic_nonlinear\n", [
        "[Newton]\ntolerance = 1e-9\nrelative_tolerance = 1e-8\nrelative_reference = first_residual\n"
        "max_iterations = 40\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
        "[Nonlinear]\nnum_increments = 4\nline_search = false"])
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1)[:, 1]
    tip = U.reshape(N + 1, -1)[-1]
    # the report's twist: the angle, seen along the undeformed bar, that the width (z) has turned
    angle = np.linalg.norm(tip[3:6])
    k = tip[3:6] / angle
    z = np.array([0.0, 0.0, 1.0])
    d = z * np.cos(angle) + np.cross(k, z) * np.sin(angle) + k * k[2] * (1.0 - np.cos(angle))
    return tip[1] / IN, tip[2] / IN, np.degrees(np.arctan2(-d[1], d[2]))


@pytest.mark.parametrize("theta, load", [
    pytest.param(*c, id=f"{c[0]}deg-{c[1]:g}lb", marks=[] if c in FAST else pytest.mark.slow) for c in READINGS])
def test_tip_deflection_and_twist_match_the_measurements(tmp_path, theta, load):
    """Tolerances: a reading error, taken from how far the readings at ``+theta`` and ``-theta`` differ, plus
    what the bar's stiffness is not known to (its real thickness and modulus were not reported)."""
    flap, edge, twist = measured(theta, load)
    w, v, phi = computed(tmp_path, theta, load)
    assert abs(w - flap) < 0.04 + 0.02 * abs(flap)
    assert abs(v - edge) < 0.06 + 0.07 * abs(edge)
    if twist is not None:
        assert abs(phi - twist) < 0.5


def test_the_tolerances_come_from_the_readings():
    """Half the largest difference between the two sides: 0.041 in flap, 0.058 in edge (inches), 0.54 degrees of twist."""
    half = np.zeros(3)
    for (theta, _), rows in READINGS.items():
        if len(rows) == 2 and rows[0][0] is not None:
            c, s = np.cos(np.radians(theta)), np.sin(np.radians(theta))
            a = np.array([(x * c + z * s, z * c - x * s) for x, z, *_ in rows])
            t = [v for r in rows for v in r[2:]]
            half = np.maximum(half, 0.5 * np.array([*np.abs(a[0] - a[1]), max(t) - min(t)]))
    np.testing.assert_allclose(half, (0.041, 0.058, 0.54), atol=0.005)
