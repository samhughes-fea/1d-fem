"""Labelled strip-heave added mass: formula, attachment, default mass unchanged.

No still-water frequency is asserted. The plate coefficient is Newman's, not fitted.
"""

from __future__ import annotations

import os
import pathlib
import shutil
import tempfile
import warnings

import numpy as np
import pytest
import scipy.sparse as sp

from onedfem.pre_processing.element_library.added_mass import (
    STRIP_HEAVE_FORMULA,
    STRIP_HEAVE_SOURCE,
    AddedMass,
    added_mass_from_settings,
    added_mass_per_element,
    element_added_mass,
    strip_heave_added_mass_per_length,
    strip_pitch_added_inertia_per_length,
)
from onedfem.processing.eigen.added_mass import add_labelled_added_mass


ELEMENT = "LinearEulerBernoulliBeamElement3D"


def _cantilever(n_elem: int = 4, L: float = 2.0, rho: float = 7850.0, section_values=None, reversed_elements=()):
    from onedfem.pre_processing.element_library.linear.beam.zosdt.euler_bernoulli.linear_euler_bernoulli_3D import (
        LinearEulerBernoulliBeamElement3D,
    )

    n_nodes = n_elem + 1
    dx = L / n_elem
    coordinates = np.array([[i * dx, 0.0, 0.0] for i in range(n_nodes)], dtype=np.float64)
    ids = np.arange(n_nodes, dtype=np.int32)
    values = {"A": 0.01, "I_x": 1.0e-9, "I_y": 1.0e-6, "I_z": 1.0e-6, "J_t": 1.0e-9, **(section_values or {})}
    section = {key: np.full(n_elem, value) for key, value in values.items()}
    material = {
        "E": np.full(n_elem, 210.0e9),
        "G": np.full(n_elem, 210.0e9 / 2.6),
        "nu": np.full(n_elem, 0.3),
        "rho": np.full(n_elem, rho),
    }
    element_dictionary = {
        "ids": np.arange(n_elem, dtype=np.int32),
        "connectivity": np.array([[i + 1, i] if i in reversed_elements else [i, i + 1] for i in range(n_elem)],
                                 dtype=np.int32),
        "types": np.array([ELEMENT] * n_elem),
        "integration_orders": {
            name: np.full(n_elem, 4, dtype=np.int64)
            for name in ("axial", "bending_y", "bending_z", "shear_y", "shear_z", "torsion", "load")
        },
    }
    grid = {"coordinates": coordinates, "ids": ids}
    point_load = np.empty((0, 9))
    distributed = np.empty((0, 9))
    temp = tempfile.mkdtemp()
    job = os.path.join(temp, "job")
    os.makedirs(os.path.join(job, "element_stiffness_matrices"), exist_ok=True)
    os.makedirs(os.path.join(job, "element_force_vectors"), exist_ok=True)
    elements, mass = [], []
    for eid in range(n_elem):
        element = LinearEulerBernoulliBeamElement3D(
            element_id=eid,
            element_dictionary=element_dictionary,
            grid_dictionary=grid,
            material_dictionary=material,
            section_dictionary=section,
            point_load_array=point_load,
            distributed_load_array=distributed,
            job_results_dir=job,
        )
        elements.append(element)
        mass.append(np.asarray(element.element_mass_matrix().M_e, dtype=np.float64))
    return {
        "elements": elements,
        "coordinates": coordinates,
        "connectivity": element_dictionary["connectivity"],
        "mass": mass,
        "temp": temp,
        "L": L,
        "n_elem": n_elem,
        "n_nodes": n_nodes,
    }


def test_strip_heave_formula_is_newman_theodorsen_plate():
    rho, c = 1025.0, 1.5
    expected = rho * np.pi * (c / 2.0) ** 2
    assert strip_heave_added_mass_per_length(rho, c) == pytest.approx(expected)
    model = AddedMass(rho_fluid=rho, chord=c)
    assert model.mass_per_length == pytest.approx(expected)
    assert model.formula == STRIP_HEAVE_FORMULA
    assert "Newman" in STRIP_HEAVE_SOURCE and "Theodorsen" in STRIP_HEAVE_SOURCE


def test_default_settings_leave_the_model_off():
    assert added_mass_from_settings({}) is None
    assert added_mass_from_settings({"added_mass": {}}) is None
    assert added_mass_from_settings({
        "added_mass": {"model": None, "rho_fluid": None, "chord": None, "heave_local_axis": "z"},
    }) is None


def test_parser_reads_added_mass_block(tmp_path):
    from onedfem.pre_processing.parsing.simulation_settings_parser import parse_simulation_settings

    path = tmp_path / "simulation_settings.txt"
    path.write_text(
        "[Simulation]\n[Type]\neigen\n\n[AddedMass]\nmodel = strip_heave\n"
        "rho_fluid = 1025\nchord = 0.4\nheave_local_axis = z\n",
        encoding="utf-8",
    )
    settings = parse_simulation_settings(str(path))
    model = added_mass_from_settings(settings)
    assert model is not None
    assert model.rho_fluid == pytest.approx(1025.0)
    assert model.chord == pytest.approx(0.4)
    assert model.heave_local_axis == "z"


def test_strip_heave_requires_rho_and_chord():
    with pytest.raises(ValueError, match="rho_fluid and chord"):
        added_mass_from_settings({"added_mass": {"model": "strip_heave", "rho_fluid": 1025.0}})
    with pytest.raises(ValueError, match="strip_heave"):
        added_mass_from_settings({"added_mass": {"model": "fitted", "rho_fluid": 1.0, "chord": 1.0}})


def test_element_added_mass_rigid_heave_is_ma_times_length():
    built = _cantilever(n_elem=2, L=2.0)
    try:
        model = AddedMass(rho_fluid=1000.0, chord=0.4, heave_local_axis="z")
        elem = built["elements"][0]
        p0, p1 = built["coordinates"][0], built["coordinates"][1]
        obj = element_added_mass(elem, p0, p1, model)
        L_e = float(np.linalg.norm(p1 - p0))
        ones_w = np.zeros(obj.M_a.shape[0])
        ones_w[2] = 1.0
        ones_w[8] = 1.0
        assert ones_w @ obj.M_a @ ones_w == pytest.approx(model.mass_per_length * L_e, rel=1e-12)
        ones_v = np.zeros_like(ones_w)
        ones_v[1] = 1.0
        ones_v[7] = 1.0
        assert abs(ones_v @ obj.M_a @ ones_v) < 1e-12 * model.mass_per_length * L_e
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_default_add_labelled_added_mass_leaves_structural_mass():
    built = _cantilever()
    try:
        ndof = built["n_nodes"] * 6
        M = sp.csr_matrix((ndof, ndof))
        for element, Me in zip(built["elements"], built["mass"]):
            dof = np.asarray(element.assemble_global_dof_indices(), dtype=int)
            M = M + sp.csr_matrix(
                (Me.ravel(), (np.repeat(dof, dof.size), np.tile(dof, dof.size))),
                shape=(ndof, ndof),
            )
        M_out, objs = add_labelled_added_mass(
            M,
            elements=built["elements"],
            coordinates=built["coordinates"],
            connectivity=built["connectivity"],
            simulation_settings={},
            total_dof=ndof,
        )
        assert objs is None
        np.testing.assert_allclose(M_out.toarray(), M.toarray(), atol=0.0, rtol=0.0)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_labelled_model_attaches_and_increases_heave_mass():
    built = _cantilever(n_elem=4, L=2.0)
    try:
        ndof = built["n_nodes"] * 6
        M = sp.csr_matrix((ndof, ndof))
        for element, Me in zip(built["elements"], built["mass"]):
            dof = np.asarray(element.assemble_global_dof_indices(), dtype=int)
            M = M + sp.csr_matrix(
                (Me.ravel(), (np.repeat(dof, dof.size), np.tile(dof, dof.size))),
                shape=(ndof, ndof),
            )
        settings = {"added_mass": {"model": "strip_heave", "rho_fluid": 1025.0, "chord": 0.5}}
        model = added_mass_from_settings(settings)
        M_out, objs = add_labelled_added_mass(
            M,
            elements=built["elements"],
            coordinates=built["coordinates"],
            connectivity=built["connectivity"],
            simulation_settings=settings,
            total_dof=ndof,
            results_dir=os.path.join(built["temp"], "primary_results"),
        )
        assert objs is not None and len(objs) == built["n_elem"]
        ones_w = np.zeros(ndof)
        ones_w[2::6] = 1.0
        added = float(ones_w @ (M_out - M) @ ones_w)
        assert added == pytest.approx(model.mass_per_length * built["L"], rel=1e-12)
        assert (M_out - M).nnz > 0
        model_path = os.path.join(built["temp"], "primary_results", "added_mass", "added_mass_model.txt")
        text = open(model_path, encoding="utf-8").read()
        assert STRIP_HEAVE_FORMULA in text
        assert "Newman" in text
        assert "not a measured frequency" in text
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_eigen_job_added_mass_block_attaches_and_default_job_is_unchanged(tmp_path):
    """``[AddedMass]`` writes the labelled model; a sibling job without the block matches air mass."""
    import logging

    from onedfem.workflow_orchestrator.run_job import process_job

    root = os.path.join(os.path.dirname(__file__), "..")
    src = os.path.join(root, "jobs", "job_smoke_eigen")

    def _run(job_dir, extra=""):
        shutil.copytree(src, job_dir)
        if extra:
            with open(os.path.join(job_dir, "simulation_settings.txt"), "a", encoding="utf-8") as handle:
                handle.write(extra)
        res = tmp_path / (os.path.basename(job_dir) + "_results")
        for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results",
                    "secondary_results", "logs", "maps", "diagnostics"):
            os.makedirs(res / sub)
        level = logging.getLogger().level
        try:
            process_job(str(job_dir), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
        finally:
            logging.getLogger().setLevel(level)
        return res

    res_default = _run(tmp_path / "job_default")
    res_labelled = _run(
        tmp_path / "job_added",
        "\n[AddedMass]\nmodel = strip_heave\nrho_fluid = 1025\nchord = 0.4\nheave_local_axis = z\n",
    )
    def _freq(res):
        files = list((res / "primary_results" / "modal_results").glob("*_frequencies.txt"))
        if not files:
            files = list((res / "primary_results").rglob("*frequencies*"))
        assert files, sorted(p.name for p in (res / "primary_results").rglob("*"))
        return np.loadtxt(files[0])

    f0 = np.sort(np.atleast_1d(_freq(res_default)).astype(float))
    f1 = np.sort(np.atleast_1d(_freq(res_labelled)).astype(float))
    n = min(f0.size, f1.size)
    assert np.all(f0[:n] > 0.0) and np.all(f1[:n] > 0.0)
    # M_a is positive semi-definite: sorted frequencies cannot rise. Heave modes fall.
    # This is not a measured frequency in water.
    np.testing.assert_array_less(f1[:n] - 1e-12, f0[:n])
    assert np.any(f1[:n] < f0[:n] - 1e-9)
    assert (res_labelled / "primary_results" / "added_mass" / "added_mass_model.txt").is_file()
    assert not (res_default / "primary_results" / "added_mass").exists()


def _rigid(n_dof: int, translation=(0.0, 0.0, 0.0), rotation=(0.0, 0.0, 0.0)) -> np.ndarray:
    """A rigid translation and small rotation about the beam axis line (both nodes on it)."""
    u = np.zeros(n_dof)
    for base in (0, 6):
        u[base:base + 3] = translation
        u[base + 3:base + 6] = rotation
    return u


def test_midchord_off_the_axis_couples_heave_and_torsion():
    """A torsion ``theta`` heaves a mid-chord point ``e`` along the chord by ``e theta``."""
    built = _cantilever(n_elem=2, L=2.0)
    try:
        elem = built["elements"][0]
        p0, p1 = built["coordinates"][0], built["coordinates"][1]
        L_e = float(np.linalg.norm(p1 - p0))
        e = 0.15
        # Chord along Y_B (edgewise), so the heave is along X_B (local z); the plate sits
        # e towards the trailing edge.
        model = AddedMass(rho_fluid=1025.0, chord=0.6, midchord=(0.0, e), chord_direction=(0.0, 1.0))
        obj = element_added_mass(elem, p0, p1, model)
        n = obj.M_a.shape[0]
        twist = _rigid(n, rotation=(1.0, 0.0, 0.0))
        heave = _rigid(n, translation=(0.0, 0.0, 1.0))
        ma_L = model.mass_per_length * L_e
        assert twist @ obj.M_a @ twist == pytest.approx(ma_L * e**2, rel=1e-12)
        assert heave @ obj.M_a @ heave == pytest.approx(ma_L, rel=1e-12)
        # theta_x x r with r = e y_local gives +e on z: heave and torsion in phase.
        assert heave @ obj.M_a @ twist == pytest.approx(ma_L * e, rel=1e-12)
        # The same plate on the axis carries no torsion.
        on_axis = element_added_mass(elem, p0, p1, AddedMass(1025.0, 0.6, chord_direction=(0.0, 1.0)))
        assert abs(twist @ on_axis.M_a @ twist) < 1e-12 * ma_L
        np.testing.assert_allclose(obj.gauss_data[0].offset, [0.0, e, 0.0], atol=1e-15)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_offset_along_the_heave_direction_does_not_couple_torsion():
    built = _cantilever(n_elem=2, L=2.0)
    try:
        elem = built["elements"][0]
        p0, p1 = built["coordinates"][0], built["coordinates"][1]
        model = AddedMass(1025.0, 0.6, midchord=(0.2, 0.0), chord_direction=(0.0, 1.0))
        obj = element_added_mass(elem, p0, p1, model)
        twist = _rigid(obj.M_a.shape[0], rotation=(1.0, 0.0, 0.0))
        assert abs(twist @ obj.M_a @ twist) < 1e-12 * model.mass_per_length
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_chord_direction_turns_the_heave_to_the_plate_normal():
    """A chord at angle ``a`` from Y_B heaves along its normal: no added mass along the chord."""
    built = _cantilever(n_elem=2, L=2.0)
    try:
        elem = built["elements"][0]
        p0, p1 = built["coordinates"][0], built["coordinates"][1]
        L_e = float(np.linalg.norm(p1 - p0))
        a = np.radians(20.0)
        t_B = (np.sin(a), np.cos(a))                     # (X, Y) in B
        model = AddedMass(1025.0, 0.5, chord_direction=t_B)
        obj = element_added_mass(elem, p0, p1, model)
        n = obj.M_a.shape[0]
        # B (X, Y) is local (z, y) on a beam along global x.
        along = _rigid(n, translation=(0.0, t_B[1], t_B[0]))
        normal = _rigid(n, translation=(0.0, -t_B[0], t_B[1]))
        ma_L = model.mass_per_length * L_e
        assert abs(along @ obj.M_a @ along) < 1e-12 * ma_L
        assert normal @ obj.M_a @ normal == pytest.approx(ma_L, rel=1e-12)
        # The default chord along Y_B is today's heave_local_axis = "z".
        default = element_added_mass(elem, p0, p1, AddedMass(1025.0, 0.5))
        along_y = element_added_mass(elem, p0, p1, AddedMass(1025.0, 0.5, chord_direction=(0.0, 2.0)))
        np.testing.assert_allclose(along_y.M_a, default.M_a, rtol=0.0, atol=1e-12 * ma_L)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_per_element_chord_and_midchord_assemble_element_by_element():
    built = _cantilever(n_elem=4, L=2.0)
    try:
        ndof = built["n_nodes"] * 6
        chord = np.array([0.8, 0.6, 0.4, 0.2])
        mid = np.column_stack([np.zeros(4), [0.1, 0.05, 0.0, -0.05]])
        settings = {"added_mass": {"model": "strip_heave", "rho_fluid": 1025.0, "chord": chord,
                                   "midchord": mid, "chord_direction": (0.0, 1.0)}}
        models = added_mass_per_element(settings, 4)
        assert [m.chord for m in models] == pytest.approx(chord.tolist())
        M_out, objs = add_labelled_added_mass(
            sp.csr_matrix((ndof, ndof)), elements=built["elements"],
            coordinates=built["coordinates"], connectivity=built["connectivity"],
            simulation_settings=settings, total_dof=ndof,
            results_dir=os.path.join(built["temp"], "primary_results"))
        dx = built["L"] / 4
        heave = np.zeros(ndof)
        heave[2::6] = 1.0
        expected = sum(strip_heave_added_mass_per_length(1025.0, c) * dx for c in chord)
        assert heave @ M_out @ heave == pytest.approx(expected, rel=1e-12)
        twist = np.zeros(ndof)
        twist[3::6] = 1.0
        expected_t = sum(strip_heave_added_mass_per_length(1025.0, c) * dx * e**2
                         for c, e in zip(chord, mid[:, 1]))
        assert twist @ M_out @ twist == pytest.approx(expected_t, rel=1e-12)
        csv = os.path.join(built["temp"], "primary_results", "added_mass", "added_mass_gauss.csv")
        with open(csv, encoding="utf-8") as handle:
            header = handle.readline().strip().split(",")
        assert header[-7:] == ["chord", "midchord_X", "midchord_Y", "r_x", "r_y", "r_z",
                               "inertia_per_length"]
        model_txt = os.path.join(os.path.dirname(csv), "added_mass_model.txt")
        with open(model_txt, encoding="utf-8") as handle:
            text = handle.read()
        assert "per element" in text
        with pytest.raises(ValueError, match="per element"):
            added_mass_from_settings(settings)
        with pytest.raises(ValueError, match="one per element"):
            added_mass_per_element(settings, 3)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_parser_reads_midchord_and_chord_direction(tmp_path):
    from onedfem.pre_processing.parsing.simulation_settings_parser import parse_simulation_settings

    path = tmp_path / "simulation_settings.txt"
    path.write_text(
        "[Simulation]\n[Type]\neigen\n\n[AddedMass]\nmodel = strip_heave\n"
        "rho_fluid = 1025\nchord = 0.4\nmidchord = 0.01, 0.12\nchord_direction = 0 1\n",
        encoding="utf-8",
    )
    model = added_mass_from_settings(parse_simulation_settings(str(path)))
    assert model.midchord == pytest.approx((0.01, 0.12))
    assert model.chord_direction == pytest.approx((0.0, 1.0))
    with pytest.raises(ValueError, match="chord_direction must not be zero"):
        AddedMass(1025.0, 0.4, chord_direction=(0.0, 0.0))


# ----------------------------------------------------------------------- given coefficients


def test_given_coefficients_assemble_the_same_matrix_as_the_deprecated_plate_input():
    """Both inputs give the same matrices to the last bit; only the old one warns."""
    built = _cantilever(n_elem=3, L=2.0)
    try:
        ndof = built["n_nodes"] * 6
        chord = np.array([0.8, 0.5, 0.3])
        place = {"model": "strip_heave", "midchord": (0.0, 0.1), "chord_direction": (0.1, 1.0)}
        old = {**place, "rho_fluid": 1025.0, "chord": chord, "rotary_inertia": True}
        new = {**place, "mass_per_length": 1025.0 * np.pi * (chord / 2.0) ** 2,
               "inertia_per_length": 1025.0 * np.pi * (chord / 2.0) ** 4 / 8.0}

        def matrix(cfg):
            return add_labelled_added_mass(
                sp.csr_matrix((ndof, ndof)), elements=built["elements"],
                coordinates=built["coordinates"], connectivity=built["connectivity"],
                simulation_settings={"added_mass": cfg}, total_dof=ndof,
                results_dir=os.path.join(built["temp"], "primary_results"))[0].toarray()

        with pytest.warns(DeprecationWarning, match="removed in 0.9.0"):
            M_old = matrix(old)
        with warnings.catch_warnings():
            warnings.simplefilter("error", DeprecationWarning)
            M_new = matrix(new)
        assert np.abs(M_new).max() > 0.0
        np.testing.assert_allclose(M_new, M_old, rtol=0.0, atol=1e-15 * np.abs(M_old).max())
        text = (pathlib.Path(built["temp"]) / "primary_results" / "added_mass" / "added_mass_model.txt").read_text()
        assert "given by the caller" in text and "\nchord =" not in text
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_parser_reads_given_coefficients(tmp_path):
    from onedfem.pre_processing.parsing.simulation_settings_parser import parse_simulation_settings

    path = tmp_path / "simulation_settings.txt"
    path.write_text(
        "[Simulation]\n[Type]\neigen\n\n[AddedMass]\nmodel = strip_heave\n"
        "mass_per_length = 2.5\ninertia_per_length = 0.01\n", encoding="utf-8")
    model = added_mass_from_settings(parse_simulation_settings(str(path)))
    assert (model.mass_per_length, model.inertia_per_length) == (2.5, 0.01)
    assert model.chord is None


@pytest.mark.parametrize("given, match", [
    ({"mass_per_length": 1.0, "rho_fluid": 1000.0, "chord": 0.2}, "not both"),
    ({"rho_fluid": 1000.0}, "go together"),
    ({"inertia_per_length": 1.0}, "needs mass_per_length"),
    ({"mass_per_length": -1.0}, "finite and >= 0"),
    ({"mass_per_length": 1.0, "rotary_inertia": True}, "inertia_per_length instead"),
])
def test_mixed_or_missing_coefficients_are_refused(given, match):
    with pytest.raises(ValueError, match=match):
        AddedMass(**given)


# ----------------------------------------------------------------------------- rotary inertia


def test_strip_pitch_formula_is_newman_flat_plate():
    rho, c = 1025.0, 1.5
    b = c / 2.0
    expected = rho * np.pi * b**4 / 8.0
    assert strip_pitch_added_inertia_per_length(rho, c) == pytest.approx(expected, rel=1e-15)
    assert expected == pytest.approx(rho * np.pi * c**4 / 128.0, rel=1e-15)
    assert AddedMass(rho, c).inertia_per_length == 0.0
    on = AddedMass(rho, c, rotary_inertia=True)
    assert on.inertia_per_length == pytest.approx(expected, rel=1e-15)
    assert "pitch" in on.formula and "Newman" in on.source
    with pytest.raises(ValueError, match="rotary_inertia"):
        AddedMass(rho, c, rotary_inertia="yes")


def test_rotary_inertia_adds_pitch_inertia_on_torsion_only():
    """Rigid twist picks up ``(m_a e**2 + I_a) L``; heave and the heave-twist term are unchanged."""
    built = _cantilever(n_elem=2, L=2.0)
    try:
        elem = built["elements"][0]
        p0, p1 = built["coordinates"][0], built["coordinates"][1]
        L_e = float(np.linalg.norm(p1 - p0))
        e = 0.15
        off = AddedMass(1025.0, 0.6, midchord=(0.0, e), chord_direction=(0.0, 1.0))
        on = AddedMass(1025.0, 0.6, midchord=(0.0, e), chord_direction=(0.0, 1.0),
                       rotary_inertia=True)
        M_off = element_added_mass(elem, p0, p1, off).M_a
        obj = element_added_mass(elem, p0, p1, on)
        n = obj.M_a.shape[0]
        twist = _rigid(n, rotation=(1.0, 0.0, 0.0))
        heave = _rigid(n, translation=(0.0, 0.0, 1.0))
        flap = _rigid(n, rotation=(0.0, 1.0, 0.0))
        ma_L = on.mass_per_length * L_e
        ia_L = on.inertia_per_length * L_e
        assert twist @ obj.M_a @ twist == pytest.approx(ma_L * e**2 + ia_L, rel=1e-12)
        assert heave @ obj.M_a @ heave == pytest.approx(ma_L, rel=1e-12)
        assert heave @ obj.M_a @ twist == pytest.approx(ma_L * e, rel=1e-12)
        # Only the torsion DOFs change, by the linear-interpolation consistent matrix.
        diff = obj.M_a - M_off
        torsion = [3, 9]
        mask = np.zeros_like(diff, dtype=bool)
        mask[np.ix_(torsion, torsion)] = True
        assert np.all(np.abs(diff[~mask]) < 1e-12 * ia_L)
        np.testing.assert_allclose(diff[np.ix_(torsion, torsion)],
                                   ia_L / 6.0 * np.array([[2.0, 1.0], [1.0, 2.0]]), rtol=1e-12)
        # A section rotation about another axis is not the plate's pitch.
        assert flap @ diff @ flap == pytest.approx(0.0, abs=1e-12 * ia_L)
        assert obj.gauss_data[0].inertia_per_length == pytest.approx(on.inertia_per_length)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_rotary_inertia_lowers_cantilever_torsion_by_the_inertia_ratio():
    """Uniform cantilever: ``f_t`` scales by ``sqrt(I_p / (I_p + I_a))`` (closed form, any mesh)."""
    built = _cantilever(n_elem=8, L=2.0)
    try:
        ndof = built["n_nodes"] * 6
        elements = built["elements"]

        def assemble(blocks):
            M = np.zeros((ndof, ndof))
            for element, Me in zip(elements, blocks):
                dof = np.asarray(element.assemble_global_dof_indices(), dtype=int)
                M[np.ix_(dof, dof)] += Me
            return M

        M = assemble(built["mass"])
        K = assemble([np.asarray(e.element_stiffness_matrix().K_e, dtype=float) for e in elements])
        I_p = 7850.0 * 1.0e-9                         # rho I_x: the section's polar inertia
        rho_f, chord = 1025.0, 0.03
        I_a = strip_pitch_added_inertia_per_length(rho_f, chord)
        settings = {"added_mass": {"model": "strip_heave", "rho_fluid": rho_f, "chord": chord,
                                   "rotary_inertia": True}}
        M_w, _ = add_labelled_added_mass(
            sp.csr_matrix(M), elements=elements, coordinates=built["coordinates"],
            connectivity=built["connectivity"], simulation_settings=settings, total_dof=ndof)
        tors = np.arange(3, ndof, 6)[1:]                 # free torsion DOFs (root clamped)
        Kt, Mt = K[np.ix_(tors, tors)], M[np.ix_(tors, tors)]
        Mw = M_w.toarray()[np.ix_(tors, tors)]
        import scipy.linalg as sla

        w_air = np.sqrt(sla.eigh(Kt, Mt, eigvals_only=True)[0])
        w_wet = np.sqrt(sla.eigh(Kt, Mw, eigvals_only=True)[0])
        ratio = np.sqrt(I_p / (I_p + I_a))
        assert ratio < 0.9
        assert w_wet / w_air == pytest.approx(ratio, rel=1e-9)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_rotary_inertia_is_off_by_default_and_read_from_settings(tmp_path):
    from onedfem.pre_processing.parsing.simulation_settings_parser import parse_simulation_settings

    base = {"model": "strip_heave", "rho_fluid": 1025.0, "chord": 0.4}
    assert added_mass_from_settings({"added_mass": base}).rotary_inertia is False
    models = added_mass_per_element({"added_mass": {**base, "rotary_inertia": True}}, 3)
    assert all(m.rotary_inertia for m in models)
    path = tmp_path / "simulation_settings.txt"
    path.write_text(
        "[Simulation]\n[Type]\neigen\n\n[AddedMass]\nmodel = strip_heave\n"
        "rho_fluid = 1025\nchord = 0.4\nrotary_inertia = true\n",
        encoding="utf-8",
    )
    assert added_mass_from_settings(parse_simulation_settings(str(path))).rotary_inertia is True
    with pytest.raises(ValueError, match="rotary_inertia"):
        added_mass_from_settings({"added_mass": {**base, "rotary_inertia": "maybe"}})
