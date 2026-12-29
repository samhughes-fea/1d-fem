"""Beams whose mass centre is off the shear centre, against published frequencies and buckling loads.

Published study: S. H. R. Eslimy-Isfahany, "Dynamic response of thin-walled composite structures with
application to aircraft wings", PhD thesis, City University London (1998),
https://openaccess.city.ac.uk/id/eprint/7719/. Its exact theory leaves out shear flexibility and rotary
inertia, and the jobs make both negligible (worked example 23, whose job writer is used here).

Tolerance: 0.1 %, plus half of the last printed digit for the frequencies. The mesh gives 0.04 % on 80
elements for the frequencies and 0.06 % on 40 for the buckling loads, and falls with the element length
squared.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
CLAMP, PIN = ("UX", "UY", "UZ", "RX", "RY", "RZ"), ("UX", "UY", "UZ", "RX")

# Goland's wing, thesis Table 4-1, with r^2 = I_alpha / m = 0.242 m^2. Figure 7-8 (frequencies) fits these
# rounded data to every printed digit, and not the 6.096 m of Table 7-1 (which gives 48.1 rad/s first).
WING = {"L": 6.0, "EI": 9.75e6, "GJ": 9.88e5, "m": 35.75, "I_alpha": 8.65, "x_alpha": 0.18}
# The wind turbine blade of Petersen (1979), Table 7-1, without axial load: Table 7-8, P = 0
BLADE = {"L": 12.0, "EI": 2.2101e7, "GJ": 5.1483e6, "m": 112.0, "I_alpha": 21.8, "x_alpha": 0.153}


@pytest.fixture(scope="module")
def ex23():
    path = ROOT / "examples" / "dynamics" / "23_coupled_modes" / "run.py"
    spec = importlib.util.spec_from_file_location("example_23_coupled_modes", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("beam, published", [
    pytest.param(WING, (49.6, 97.0, 248.9, 355.6, 451.5), id="wing"),
    pytest.param(BLADE, (10.8, 64.4, 71.2, 179.5, 212.3), id="blade"),
])
def test_coupled_cantilever_frequencies(tmp_path, ex23, beam, published):
    """The first five frequencies (rad/s) in flap and twist, clamped at one end."""
    f, modes = ex23.run(ex23.write_job(str(tmp_path / "beam"), beam, 80), str(tmp_path))
    f, _ = ex23.flap_torsion(f, modes, 5)
    np.testing.assert_allclose(f, published, rtol=1e-3, atol=0.05)


@pytest.mark.parametrize("root, tip, published", [
    pytest.param(CLAMP, (), 6.5168e5, id="clamped-free"),
    pytest.param(PIN, PIN[1:], 2.2845e6, id="pinned-pinned"),
    pytest.param(CLAMP, PIN[1:], 3.3631e6, id="clamped-pinned"),
    pytest.param(CLAMP, CLAMP[1:], 3.8018e6, id="clamped-clamped"),
])
def test_coupled_column_buckling(tmp_path, ex23, root, tip, published):
    """The wing as a column (Table 4-2, N): flexural-torsional buckling under a load at the centroid."""
    from onedfem.workflow_orchestrator.run_job import process_job

    n, load = 40, 1.0e5
    job, res = Path(ex23.write_job(str(tmp_path / "column"), WING, n)), tmp_path / "results"
    held = [(0, d) for d in root] + [(n, d) for d in tip]
    (job / "prescribed_displacement.txt").write_text(
        "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
        + "".join(f"{i} {node} {d} 0.0 displacement\n" for i, (node, d) in enumerate(held)), encoding="utf-8")
    (job / "point_load.txt").write_text("[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
                                        f"{WING['L']} 0 0 {-load} 0 0 0 0 0\n", encoding="utf-8")
    (job / "simulation_settings.txt").write_text(
        "[Simulation]\n[Type]\nbuckling\n\n[Buckling]\nenabled = true\nnum_modes = 1\n"
        "buckling_prestress = linear_static\nbuckling_load_factor = 1.0\n", encoding="utf-8")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    factors = np.loadtxt(next((res / "primary_results" / "modal_results").glob("*_buckling_load_factors.txt")), ndmin=1)
    assert load * factors[0] == pytest.approx(published, rel=1e-3)
