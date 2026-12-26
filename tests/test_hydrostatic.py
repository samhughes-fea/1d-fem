"""Weight and buoyancy prestress for eigen jobs: loads, neutral buoyancy, Greenhill, runner wiring."""

from __future__ import annotations

import logging
import os
import shutil
import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from onedfem.pre_processing.element_library.hydrostatic import (
    Hydrostatic,
    element_hydrostatic,
    hydrostatic_per_element,
)
from onedfem.pre_processing.element_library.rotating_frame import Rotation
from onedfem.processing.eigen.hydrostatic import assemble_hydrostatic, hydrostatic_prestress
from onedfem.processing.eigen.rotating_frame import rotating_frame_vibration

from tests.test_rotating_frame import _cantilever

GREENHILL = 7.837347  # q L**3 / EI at which a free-standing uniform column buckles under its weight


def _models(n, **kw):
    return [Hydrostatic(**kw) for _ in range(n)]


def _lowest_eigenvalue(K, free):
    return float(sla.eigvalsh(K[np.ix_(free, free)].toarray())[0])


def test_rigid_translation_sees_weight_minus_buoyancy(tmp_path):
    n, L, A, rho = 4, 2.0, 1e-3, 1000.0
    els, xyz, conn, K, M, bc = _cantilever(tmp_path, n, L=L, A=A, rho=rho)
    g = np.array([0.0, 0.0, -9.81])
    area, rho_f = 2.5e-3, 1025.0
    f, K_load, _ = assemble_hydrostatic(
        els, xyz, conn, _models(n, gravity=g, rho_fluid=rho_f, area=area), K.shape[0])
    down = np.zeros(K.shape[0])
    down[2::6] = 1.0
    expected = (rho * A - rho_f * area) * L * g[2]
    assert down @ f == pytest.approx(expected, rel=1e-12)
    # weight only, buoyancy only
    f_w, _, _ = assemble_hydrostatic(els, xyz, conn, _models(n, gravity=g), K.shape[0])
    f_b, _, _ = assemble_hydrostatic(
        els, xyz, conn, _models(n, gravity=g, weight=False, rho_fluid=rho_f, area=area), K.shape[0])
    np.testing.assert_allclose(f_w + f_b, f, rtol=0.0, atol=1e-12 * abs(expected))
    assert down @ f_b == pytest.approx(-rho_f * area * L * g[2], rel=1e-12)


def test_neutral_buoyancy_at_the_mass_centre_leaves_no_load(tmp_path):
    """A section as dense as the water, buoyant at its mass centre, carries no net load or stiffness."""
    n = 3
    els, xyz, conn, K, M, bc = _cantilever(tmp_path, n, A=1e-3, rho=1025.0)
    model = _models(n, gravity=(3.0, -4.0, 9.0), rho_fluid=1025.0, area=1e-3)
    f, K_load, _ = assemble_hydrostatic(els, xyz, conn, model, K.shape[0])
    assert np.max(np.abs(f)) < 1e-12
    assert abs(K_load).max() < 1e-12


def test_buoyancy_off_the_axis_twists_and_stiffens_like_a_pendulum(tmp_path):
    """Buoyancy ``B`` up at ``h`` above the axis: torque ``B h theta`` restoring, ``f`` along the axis zero."""
    n, L = 2, 1.0
    els, xyz, conn, K, M, bc = _cantilever(tmp_path, n, L=L)
    h, area, rho_f, g = 0.1, 0.02, 1000.0, 9.81
    # beam along global x, gravity along -z (global = element axes); B (X, Y) is local (z, y)
    obj = element_hydrostatic(els[0], xyz[0], xyz[1],
                              Hydrostatic(gravity=(0.0, 0.0, -g), weight=False, rho_fluid=rho_f,
                                          area=area, centre=(h, 0.0)))
    B_L = rho_f * area * g * (L / n)
    roll = np.zeros(12)
    roll[[3, 9]] = 1.0
    # theta_x rotates the centre (0, 0, h) by -h theta along y: no work by a vertical force
    assert roll @ obj.f_s == pytest.approx(0.0, abs=1e-12 * B_L)
    assert roll @ obj.K_load @ roll == pytest.approx(B_L * h, rel=1e-12)
    # the same buoyancy below the axis destabilises
    below = element_hydrostatic(els[0], xyz[0], xyz[1],
                                Hydrostatic(gravity=(0.0, 0.0, -g), weight=False, rho_fluid=rho_f,
                                            area=area, centre=(-h, 0.0)))
    assert roll @ below.K_load @ roll == pytest.approx(-B_L * h, rel=1e-12)


@pytest.mark.parametrize("load", ["weight", "buoyancy"])
def test_standing_column_buckles_at_greenhill(tmp_path, load):
    """Clamped at the base, free on top: the column buckles at ``q L**3 / EI = 7.837``."""
    n, L, E, A, I, rho = 24, 2.0, 1e9, 1e-3, 1e-7, 1000.0
    els, xyz, conn, K, M, bc = _cantilever(tmp_path, n, L=L, E=E, A=A, Iy=I, Iz=I, rho=rho)
    q_crit = GREENHILL * E * I / L**3
    free = np.arange(6, K.shape[0])
    for factor, sign in ((0.98, 1.0), (1.02, -1.0)):
        if load == "weight":
            # weight towards the clamp (-x) compresses the column
            g = factor * q_crit / (rho * A)
            settings = {"hydrostatic": {"gravity": (-g, 0.0, 0.0)}}
        else:
            # gravity +x: buoyancy pushes towards the clamp, weight off
            area, rho_f = 2e-3, 1025.0
            g = factor * q_crit / (rho_f * area)
            settings = {"hydrostatic": {"gravity": (g, 0.0, 0.0), "weight": False,
                                        "rho_fluid": rho_f, "area": area}}
        state = hydrostatic_prestress(els, xyz, conn, K, bc, settings)
        assert np.sign(_lowest_eigenvalue(K + state.K_h, free)) == sign


def test_hanging_raises_and_standing_lowers_the_first_bending_frequency(tmp_path):
    n = 12
    els, xyz, conn, K, M, bc = _cantilever(tmp_path, n, L=2.0)
    free = np.arange(6, K.shape[0])
    ix = np.ix_(free, free)

    def first(settings):
        Kt = K
        if settings:
            Kt = K + hydrostatic_prestress(els, xyz, conn, K, bc, settings).K_h
        return float(sla.eigh(Kt[ix].toarray(), M[ix].toarray(), eigvals_only=True)[0])

    still = first(None)
    hanging = first({"hydrostatic": {"gravity": (9.81, 0.0, 0.0)}})
    standing = first({"hydrostatic": {"gravity": (-9.81, 0.0, 0.0)}})
    assert hanging > still > standing
    # small load: the change is linear in g, so hanging and standing move the same amount
    assert (hanging - still) == pytest.approx(still - standing, rel=1e-3)


def test_rotating_frame_takes_the_static_load_into_its_prestress(tmp_path):
    """At a vanishing spin the rotating-frame path matches the still path with the same dead load."""
    n = 8
    els, xyz, conn, K, M, bc = _cantilever(tmp_path, n, L=2.0)
    settings = {"hydrostatic": {"gravity": (9.81, 0.0, 0.0), "rho_fluid": 400.0, "area": 1e-3}}
    state = hydrostatic_prestress(els, xyz, conn, K, bc, settings)
    free = np.arange(6, K.shape[0])
    ix = np.ix_(free, free)
    lam = sla.eigh((K + state.K_h)[ix].toarray(), M[ix].toarray(), eigvals_only=True)[:4]
    still = np.sqrt(lam) / (2.0 * np.pi)
    r = rotating_frame_vibration(els, xyz, conn, K, M, bc, Rotation(1e-9, (0.0, 0.0, 1.0)), 4,
                                 gyroscopic=False, static_load=(state.f_s, state.K_load))
    np.testing.assert_allclose(r.frequencies_hz, still, rtol=1e-6)
    np.testing.assert_allclose(r.U_centrifugal, state.U_s, rtol=1e-6, atol=1e-15)


def test_settings_are_off_by_default_and_refuse_half_a_buoyancy():
    assert hydrostatic_per_element({}, 3) is None
    assert hydrostatic_per_element({"hydrostatic": {"gravity": None}}, 3) is None
    with pytest.raises(ValueError, match="gravity is not"):
        hydrostatic_per_element({"hydrostatic": {"rho_fluid": 1025.0, "area": 0.1}}, 3)
    with pytest.raises(ValueError, match="both rho_fluid and area"):
        hydrostatic_per_element({"hydrostatic": {"gravity": (0, 0, -9.81), "rho_fluid": 1025.0}}, 3)
    per = hydrostatic_per_element({"hydrostatic": {
        "gravity": (0, 0, -9.81), "rho_fluid": 1025.0, "area": [0.3, 0.2, 0.1],
        "centre": [[0.0, 0.1], [0.0, 0.05], [0.0, 0.0]]}}, 3)
    assert [m.area for m in per] == pytest.approx([0.3, 0.2, 0.1])
    assert per[0].centre == pytest.approx((0.0, 0.1))
    with pytest.raises(ValueError, match="one per element"):
        hydrostatic_per_element({"hydrostatic": {"gravity": (0, 0, -9.81), "rho_fluid": 1.0,
                                                 "area": [0.3, 0.2]}}, 3)


def test_parser_reads_the_hydrostatic_block(tmp_path):
    from onedfem.pre_processing.parsing.simulation_settings_parser import parse_simulation_settings

    path = tmp_path / "simulation_settings.txt"
    path.write_text(
        "[Simulation]\n[Type]\neigen\n\n[Hydrostatic]\ngravity = 0, 0, -9.81\nweight = false\n"
        "rho_fluid = 1025\narea = 0.2\ncentre = 0.01, 0.12\n",
        encoding="utf-8",
    )
    (model,) = hydrostatic_per_element(parse_simulation_settings(str(path)), 1)
    assert model.gravity == pytest.approx((0.0, 0.0, -9.81))
    assert model.weight is False
    assert model.buoyancy_per_length == pytest.approx(1025.0 * 0.2 * 9.81)
    assert model.centre == pytest.approx((0.01, 0.12))


def test_eigen_job_hydrostatic_block_changes_the_modes(tmp_path):
    """``[Hydrostatic]`` in an eigen job writes the static state and moves the frequencies."""
    from onedfem.workflow_orchestrator.run_job import process_job

    root = os.path.join(os.path.dirname(__file__), "..")
    src = os.path.join(root, "jobs", "job_smoke_eigen")

    def _run(name, extra=""):
        job_dir = tmp_path / name
        shutil.copytree(src, job_dir)
        if extra:
            with open(job_dir / "simulation_settings.txt", "a", encoding="utf-8") as handle:
                handle.write(extra)
        res = tmp_path / (name + "_results")
        for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results",
                    "secondary_results", "logs", "maps", "diagnostics"):
            os.makedirs(res / sub)
        level = logging.getLogger().level
        try:
            process_job(str(job_dir), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
        finally:
            logging.getLogger().setLevel(level)
        files = list((res / "primary_results").rglob("*frequencies*"))
        assert files
        return res, np.sort(np.atleast_1d(np.loadtxt(files[0])).astype(float))

    _, f0 = _run("job_default")
    res, f1 = _run("job_hydro", "\n[Hydrostatic]\ngravity = 2000, 0, 0\n")
    assert (res / "primary_results" / "hydrostatic" / "U_static.csv").is_file()
    assert (res / "primary_results" / "hydrostatic" / "hydrostatic_model.txt").is_file()
    n = min(f0.size, f1.size)
    assert np.any(np.abs(f1[:n] - f0[:n]) > 1e-9 * f0[:n])


def test_given_buoyancy_is_the_deprecated_density_and_area(tmp_path):
    """Both inputs give the same load and load stiffness; only the old one warns."""
    n, area = 3, np.array([0.02, 0.015, 0.01])
    els, xyz, conn, K, M, bc = _cantilever(tmp_path, n)
    g = (3.0, -4.0, 9.0)
    old = {"gravity": g, "rho_fluid": 1025.0, "area": area, "centre": (0.05, 0.02)}
    new = {"gravity": g, "buoyancy_per_length": 1025.0 * area * np.linalg.norm(g), "centre": (0.05, 0.02)}
    with pytest.warns(DeprecationWarning, match="removed in 0.9.0"):
        models_old = hydrostatic_per_element({"hydrostatic": old}, n)
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        models_new = hydrostatic_per_element({"hydrostatic": new}, n)
    f_old, K_old = assemble_hydrostatic(els, xyz, conn, models_old, K.shape[0])[:2]
    f_new, K_new = assemble_hydrostatic(els, xyz, conn, models_new, K.shape[0])[:2]
    np.testing.assert_allclose(f_new, f_old, rtol=0.0, atol=1e-14 * np.abs(f_old).max())
    np.testing.assert_allclose(K_new.toarray(), K_old.toarray(), rtol=0.0, atol=1e-14 * np.abs(K_old).max())
    with pytest.raises(ValueError, match="not both"):
        hydrostatic_per_element({"hydrostatic": {**old, "buoyancy_per_length": 1.0}}, n)
    with pytest.raises(ValueError, match="not zero"):
        Hydrostatic(gravity=(0.0, 0.0, 0.0), buoyancy_per_length=1.0)
