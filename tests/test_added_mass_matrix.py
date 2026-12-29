"""Added mass as a full matrix over the span (``[AddedMass] model = matrix``).

Each check is labelled with its kind (equations, numerics, code to code,
measurement), its reference and its tolerance; docs/v/V20_added_mass_matrix.md
lists them. No still-water frequency is fitted.
"""

from __future__ import annotations

import os
import pathlib
import shutil

import numpy as np
import pytest
import scipy.linalg as sla
import scipy.sparse as sp

from onedfem.pre_processing import (
    AddedMass,
    AddedMassMatrix,
    added_mass_matrix_from_settings,
    added_mass_per_element,
    element_added_mass,
)
from onedfem.pre_processing.element_library.added_mass_matrix import PITCH_MATRIX_WARNING, beam_span_layout
from onedfem.processing.eigen.added_mass import add_labelled_added_mass, assemble_added_mass_matrix
from tests.test_added_mass import _cantilever

DATA = pathlib.Path(__file__).parent / "data"

# Uniform steel cantilever 5 chords long (Lindholm et al. 1965 plate): chord, thickness, densities.
CHORD, THICK, STEEL, WATER = 0.2032, 0.00484, 7830.0, 1000.0
LENGTH = 5.0 * CHORD
# The plate's own section: flap bending about y (heave along local z), edgewise about z.
PLATE = {"A": CHORD * THICK, "I_y": CHORD * THICK**3 / 12.0, "I_z": THICK * CHORD**3 / 12.0,
         "I_x": CHORD * THICK * (CHORD**2 + THICK**2) / 12.0, "J_t": CHORD * THICK**3 / 3.0}


def _steel_plate(n_elem):
    return _cantilever(n_elem=n_elem, L=LENGTH, rho=STEEL, section_values=PLATE)


def _plate():
    """bem's finite_plate_added_mass of this plate, stored with its source (tests/data/README.md)."""
    with np.load(DATA / "finite_plate_5_chords.npz") as data:
        return {key: np.array(data[key]) for key in data.files}


def _assembled(built):
    ndof = built["n_nodes"] * 6
    M = np.zeros((ndof, ndof))
    K = np.zeros((ndof, ndof))
    for element, Me in zip(built["elements"], built["mass"]):
        dof = np.asarray(element.assemble_global_dof_indices(), dtype=int)
        M[np.ix_(dof, dof)] += Me
        K[np.ix_(dof, dof)] += np.asarray(element.element_stiffness_matrix().K_e, dtype=float)
    return K, M, ndof


def _add(built, settings, M):
    return add_labelled_added_mass(
        sp.csr_matrix(M), elements=built["elements"], coordinates=built["coordinates"],
        connectivity=built["connectivity"], simulation_settings=settings, total_dof=M.shape[0])


def _gauss_stations(built, n_gauss=4):
    """Stations at every element's Gauss points, with the weights times ``detJ``."""
    xg, wg = np.polynomial.legendre.leggauss(n_gauss)
    span, weight = [], []
    for e in range(built["n_elem"]):
        h = built["L"] / built["n_elem"]
        span.extend(e * h + 0.5 * h * (1.0 + xg))
        weight.extend(0.5 * h * wg)
    return np.array(span), np.array(weight)


def _flap_frequencies(K, M, ndof, n=3):
    free = np.array([i for i in range(6, ndof) if i % 6 in (2, 4)])  # w, theta_y; root clamped
    return np.sqrt(sla.eigh(K[np.ix_(free, free)], M[np.ix_(free, free)], eigvals_only=True)[:n])


# --- Equations -----------------------------------------------------------------------------


@pytest.mark.parametrize("midchord, chord_direction", [((0.0, 0.0), None), ((0.01, 0.03), (0.3, 1.0))])
def test_equations_a_diagonal_matrix_of_strip_masses_is_the_strip_model(midchord, chord_direction):
    """Equations. Stations at the Gauss points with ``heave_kg = diag(m_a' w detJ)`` and
    ``pitch_kg_m2 = diag(I_a' w detJ)`` are the strip model's own quadrature, so ``M_a`` is the
    same matrix. Reference: ``element_added_mass``. Tolerance 1e-12 relative: round-off only."""
    built = _cantilever(n_elem=4, L=2.0)
    try:
        _, M, ndof = _assembled(built)
        m_a, i_a = 3.0, 0.02
        span, weight = _gauss_stations(built)
        strip = {"model": "strip_heave", "mass_per_length": m_a, "inertia_per_length": i_a,
                 "midchord": midchord, "chord_direction": chord_direction}
        with pytest.warns(UserWarning, match="thickness_ratio"):
            matrix = {"model": "matrix", "span_m": span, "heave_kg": np.diag(m_a * weight),
                      "pitch_kg_m2": np.diag(i_a * weight), "midchord": midchord,
                      "chord_direction": chord_direction}
            M_m, stations = _add(built, {"added_mass": matrix}, M)
        M_s, _ = _add(built, {"added_mass": strip}, M)
        M_a_strip = M_s.toarray() - M
        np.testing.assert_allclose(M_m.toarray() - M, M_a_strip, rtol=0.0, atol=1e-12 * np.abs(M_a_strip).max())
        assert len(stations) == span.size
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_equations_a_rigid_heave_carries_the_sum_of_the_matrix():
    """Equations. A rigid heave ``w = 1`` at every station gives ``U^T M_a U = sum(heave_kg)``;
    a rigid pitch about the axis ``sum(pitch_kg_m2)``. Reference: the kinetic energy of the module
    notes. Tolerance 1e-12 relative: round-off only."""
    plate = _plate()
    built = _cantilever(n_elem=8, L=LENGTH)
    try:
        _, M, ndof = _assembled(built)
        with pytest.warns(UserWarning):
            matrix = AddedMassMatrix(plate["span_m"], plate["heave_kg"], plate["pitch_kg_m2"])
        M_a, _ = assemble_added_mass_matrix(built["elements"], built["coordinates"], built["connectivity"],
                                            matrix, ndof)
        heave = np.zeros(ndof)
        heave[2::6] = 1.0
        pitch = np.zeros(ndof)
        pitch[3::6] = 1.0
        assert heave @ M_a @ heave == pytest.approx(plate["heave_kg"].sum(), rel=1e-12)
        assert pitch @ M_a @ pitch == pytest.approx(plate["pitch_kg_m2"].sum(), rel=1e-12)
        assert heave @ M_a @ pitch == pytest.approx(0.0, abs=1e-12 * plate["heave_kg"].sum())
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


# --- Numerics ------------------------------------------------------------------------------


def test_numerics_assembled_matrix_is_symmetric_semi_definite_and_converges():
    """Numerics. ``M_a`` is symmetric and positive semi-definite (round-off, 1e-12 of its largest
    eigenvalue). The first three flap frequencies in water converge with the mesh at the cubic
    Hermite element's rate: from 10 to 20 to 40 elements each change is at least 12 times smaller
    than the last (fourth order gives 16; 15.4 to 16.0 is seen), and the 20-to-40 change is below
    1e-4 relative (1.6e-5 is seen in mode 3)."""
    plate = _plate()
    freqs = []
    for n_elem in (10, 20, 40):
        built = _steel_plate(n_elem)
        try:
            K, M, ndof = _assembled(built)
            M_w, _ = _add(built, {"added_mass": {"model": "matrix", "span_m": plate["span_m"],
                                                 "heave_kg": plate["heave_kg"]}}, M)
            M_a = M_w.toarray() - M
            assert np.abs(M_a - M_a.T).max() == 0.0
            lam = np.linalg.eigvalsh(M_a)
            assert lam[0] >= -1e-12 * lam[-1]
            freqs.append(_flap_frequencies(K, M_w.toarray(), ndof))
        finally:
            shutil.rmtree(built["temp"], ignore_errors=True)
    d1, d2 = np.abs(freqs[1] - freqs[0]), np.abs(freqs[2] - freqs[1])
    assert np.all(d1 >= 12.0 * d2)
    assert np.all(d2 < 1e-4 * freqs[2])


def test_numerics_a_station_either_side_of_a_node_gives_the_same_matrix():
    """Numerics. The heave row is continuous across a node (Hermite ``w`` and ``w'``), so a station
    just before a node (read in the element before, at ``xi`` near 1) and just after it (the next
    element, ``xi`` near -1) give the same ``M_a``. Tolerance 1e-9 of its largest entry: the two
    stations are 2e-12 m apart."""
    built = _cantilever(n_elem=4, L=2.0)
    try:
        _, M, ndof = _assembled(built)
        M_a = []
        for s in (1.0 - 1e-12, 1.0 + 1e-12):
            M_w, stations = _add(built, {"added_mass": {"model": "matrix", "span_m": [0.3, s, 1.7],
                                                        "heave_kg": np.diag([1.0, 2.0, 1.0])}}, M)
            M_a.append(M_w.toarray() - M)
            assert stations[1].element_id == (1 if s < 1.0 else 2)
        np.testing.assert_allclose(M_a[0], M_a[1], rtol=0.0, atol=1e-9 * np.abs(M_a[0]).max())
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_span_is_measured_along_the_chain_whichever_way_elements_point():
    xyz = np.zeros((4, 3))
    xyz[:, 0] = [0.0, 1.0, 3.0, 3.0]
    xyz[3, 1] = 2.0  # a bent chain: 1 m, 2 m, then 2 m sideways
    layout = beam_span_layout(xyz, [(0, 1), (2, 1), (2, 3)])
    assert [(k, s0, s1, rev) for k, s0, s1, rev in layout] == [
        (0, 0.0, 1.0, False), (1, 1.0, 3.0, True), (2, 3.0, 5.0, False)]


# --- Code to code --------------------------------------------------------------------------


def test_code_to_code_strip_theory_reads_low_on_the_five_chord_plate():
    """Code to code. With bem's finite-plate matrix (bem d5ffc235, 48 x 8 panels, stored) the
    strip model's first three bending frequencies are 7.6, 9.3 and 12.4 % low. Reference: bem V7
    (7.6 and 9.3 % at five chords, which agree with a doublet-panel shell model's 7.6 and 9.4 %),
    and 12.4 % for mode 3 from the same calculation. Tolerance 0.05 percentage points: the
    references are given to 0.1 %."""
    plate = _plate()
    built = _steel_plate(40)
    try:
        K, M, ndof = _assembled(built)
        m_a = WATER * np.pi * (CHORD / 2.0) ** 2
        M_m, _ = _add(built, {"added_mass": {"model": "matrix", "span_m": plate["span_m"],
                                             "heave_kg": plate["heave_kg"]}}, M)
        M_s, _ = _add(built, {"added_mass": {"model": "strip_heave", "mass_per_length": m_a}}, M)
        f_m = _flap_frequencies(K, M_m.toarray(), ndof)
        f_s = _flap_frequencies(K, M_s.toarray(), ndof)
        low = 100.0 * (1.0 - f_s / f_m)
        np.testing.assert_allclose(low, [7.6, 9.3, 12.4], atol=0.05)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_measurement_water_over_air_on_the_five_chord_plate():
    """Measurement. Water/air frequency ratios in bending modes 1 to 3, 0.464, 0.475 and 0.492:
    Lindholm, Kana, Chu and Abramson (1965), Elastic vibration characteristics of cantilever
    plates in water, J. Ship Research 9, 11-22. Second-hand: not read in the paper, but as bem V7
    quotes them from later papers. Tolerance 3.5 %: potential flow sits
    1 to 2.3 % above this test (bem V7), and the quoted numbers vary by up to 3 % between papers."""
    plate = _plate()
    built = _steel_plate(40)
    try:
        K, M, ndof = _assembled(built)
        M_m, _ = _add(built, {"added_mass": {"model": "matrix", "span_m": plate["span_m"],
                                             "heave_kg": plate["heave_kg"]}}, M)
        ratio = _flap_frequencies(K, M_m.toarray(), ndof) / _flap_frequencies(K, M, ndof)
        np.testing.assert_allclose(ratio, [0.464, 0.475, 0.492], rtol=0.035)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


# --- Jobs ----------------------------------------------------------------------------------


def _run_job(tmp_path, name, extra, files=None):
    import logging

    from onedfem.workflow_orchestrator.run_job import process_job

    src = os.path.join(os.path.dirname(__file__), "..", "jobs", "job_smoke_eigen")
    job = tmp_path / name
    shutil.copytree(src, job)
    for fname, writer in (files or {}).items():
        writer(job / fname)
    with open(job / "simulation_settings.txt", "a", encoding="utf-8") as handle:
        handle.write(extra)
    res = tmp_path / (name + "_results")
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results",
                "secondary_results", "logs", "maps", "diagnostics"):
        os.makedirs(res / sub)
    level = logging.getLogger().level
    try:
        process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    finally:
        logging.getLogger().setLevel(level)
    files = list((res / "primary_results").rglob("*frequencies*"))
    assert files, sorted(p.name for p in (res / "primary_results").rglob("*"))
    return res, np.sort(np.atleast_1d(np.loadtxt(files[0])).astype(float))


def test_eigen_job_reads_matrix_file_and_matches_the_strip_job(tmp_path):
    """Equations, end to end. An eigen job with ``model = matrix`` and a ``matrix_file`` of
    diagonal strip masses at the Gauss points gives the strip job's frequencies. Tolerance 1e-9
    relative: round-off of the eigen solve."""
    m_a = 4.0
    xg, wg = np.polynomial.legendre.leggauss(4)
    h = 0.5  # job_smoke_eigen: four elements of 0.5 m from x = 0
    span = np.concatenate([e * h + 0.5 * h * (1.0 + xg) for e in range(4)])
    weight = np.tile(0.5 * h * wg, 4)

    def write(path):
        np.savez(path, span_m=span, heave_kg=np.diag(m_a * weight))

    res_m, f_m = _run_job(tmp_path, "job_matrix",
                          "\n[AddedMass]\nmodel = matrix\nmatrix_file = plate.npz\nmatrix_source = diagonal test\n",
                          {"plate.npz": write})
    _, f_s = _run_job(tmp_path, "job_strip", f"\n[AddedMass]\nmodel = strip_heave\nmass_per_length = {m_a}\n")
    _, f_0 = _run_job(tmp_path, "job_air", "")
    np.testing.assert_allclose(f_m, f_s, rtol=1e-9)
    assert np.any(f_m < f_0 - 1e-9)
    out = res_m / "primary_results" / "added_mass"
    text = (out / "added_mass_model.txt").read_text(encoding="utf-8")
    assert "model = matrix" in text and "matrix_source = diagonal test" in text
    assert "pitch = none" in text and "not a measured frequency" in text
    rows = np.loadtxt(out / "added_mass_stations.csv", delimiter=",", skiprows=1)
    assert rows.shape == (16, 11)
    np.testing.assert_allclose(rows[:, 1], span, rtol=1e-14)


# --- Refused input -------------------------------------------------------------------------


def _good():
    return {"model": "matrix", "span_m": [0.2, 1.0, 1.8], "heave_kg": np.diag([1.0, 2.0, 1.0])}


@pytest.mark.parametrize("change, match", [
    ({"span_m": [0.2, 1.0]}, r"heave_kg must have shape \(2, 2\)"),
    ({"span_m": [0.2, 0.2, 1.8]}, "strictly increasing"),
    ({"span_m": [0.2, np.nan, 1.8]}, "span_m must be finite"),
    ({"span_m": [[0.2, 1.0, 1.8]]}, r"span_m must be one or more stations"),
    ({"heave_kg": np.ones((3, 2))}, r"must have shape \(3, 3\)"),
    ({"heave_kg": np.diag([1.0, np.inf, 1.0])}, "heave_kg must be finite"),
    ({"heave_kg": np.diag([1.0, 2.0, 1.0]) + np.triu(np.ones((3, 3)), 1) * 1e-6}, "must be symmetric"),
    ({"heave_kg": np.diag([1.0, -1e-3, 1.0])}, "positive semi-definite"),
    ({"pitch_kg_m2": np.array([[1.0, 2.0, 0.0], [2.0, 1.0, 0.0], [0.0, 0.0, 1.0]])}, "positive semi-definite"),
    ({"mass_per_length": 2.0}, "counted twice"),
    ({"inertia_per_length": 0.1}, "counted twice"),
    ({"rho_fluid": 1000.0, "chord": 0.2}, "counted twice"),
    ({"rotary_inertia": True}, "counted twice"),
    ({"span_m": None}, "needs span_m and heave_kg"),
    ({"model": "strip_heave", "mass_per_length": 2.0}, "go with model = matrix"),
    ({"model": None}, "go with model = matrix"),
    ({"heave_local_axis": "x"}, "heave_local_axis"),
])
def test_inputs_that_would_give_a_wrong_number_are_refused(change, match):
    with pytest.raises(ValueError, match=match):
        added_mass_matrix_from_settings({"added_mass": {**_good(), **change}})


def test_strip_readers_refuse_the_matrix_model():
    with pytest.raises(ValueError, match="added_mass_matrix_from_settings"):
        added_mass_per_element({"added_mass": _good()}, 4)


def test_tolerances_allow_round_off_only():
    """A matrix symmetric and semi-definite to round-off is accepted, and stored exactly symmetric."""
    rng = np.random.default_rng(0)
    A = rng.standard_normal((6, 6))
    H = A @ A.T
    H = H - np.linalg.eigvalsh(H)[0] * np.eye(6)  # smallest eigenvalue at 0, to round-off
    H[0, 1] += 1e-15 * np.abs(H).max()
    matrix = AddedMassMatrix(np.linspace(0.1, 1.9, 6), H)
    assert np.array_equal(matrix.heave_kg, matrix.heave_kg.T)


def test_stations_off_the_beam_and_branched_meshes_are_refused():
    built = _cantilever(n_elem=4, L=2.0)
    try:
        _, M, ndof = _assembled(built)
        with pytest.raises(ValueError, match="outside the beam"):
            _add(built, {"added_mass": {**_good(), "span_m": [0.2, 1.0, 2.1]}}, M)
        _add(built, {"added_mass": {**_good(), "span_m": [0.0, 1.0, 2.0 * (1 + 1e-12)]}}, M)  # round-off: on the beam
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)
    xyz = np.zeros((5, 3))
    xyz[:, 0] = [0.0, 1.0, 2.0, 1.0, 1.0]
    xyz[3:, 1] = [1.0, -1.0]
    with pytest.raises(ValueError, match="unbranched"):
        beam_span_layout(xyz, [(0, 1), (1, 2), (1, 3)])
    with pytest.raises(ValueError, match="end of the beam"):
        beam_span_layout(xyz, [(1, 2), (0, 1)])


def test_pitch_matrix_warns_that_it_is_not_recommended_yet():
    with pytest.warns(UserWarning, match="thickness_ratio") as record:
        AddedMassMatrix([0.5, 1.5], np.eye(2), pitch_kg_m2=np.eye(2) * 0.1)
    assert str(record[0].message) == PITCH_MATRIX_WARNING
    matrix = AddedMassMatrix([0.5, 1.5], np.eye(2), pitch_kg_m2=np.zeros((2, 2)))
    assert not matrix.has_pitch


def test_parser_reads_the_matrix_block_and_resolves_the_file(tmp_path):
    from onedfem.pre_processing.parsing.simulation_settings_parser import parse_simulation_settings

    path = tmp_path / "simulation_settings.txt"
    path.write_text("[Type]\neigen\n[AddedMass]\nmodel = matrix\nmatrix_file = water/plate.npz\n"
                    "matrix_source = bem d5ffc235\nmidchord = 0.01, 0.02\n", encoding="utf-8")
    settings = parse_simulation_settings(str(path))
    am = settings["added_mass"]
    assert am["model"] == "matrix"
    assert am["matrix_file"] == str(tmp_path / "water" / "plate.npz")
    assert am["matrix_source"] == "bem d5ffc235"
    with pytest.raises(FileNotFoundError, match="plate.npz"):
        added_mass_matrix_from_settings(settings)
    (tmp_path / "water").mkdir()
    np.savez(tmp_path / "water" / "plate.npz", span_m=[0.5, 1.5], heave_kg=np.eye(2))
    matrix = added_mass_matrix_from_settings(settings)
    assert matrix.n_stations == 2 and matrix.matrix_source == "bem d5ffc235"
    np.testing.assert_array_equal(matrix.midchord, [0.01, 0.02])
    am["span_m"] = [0.5, 1.5]
    with pytest.raises(ValueError, match="not both"):
        added_mass_matrix_from_settings(settings)


def test_strip_model_is_unchanged_by_the_shared_rows():
    """The strip model reads its rows through the same helper as the matrix model; its matrix
    on a twisted, offset element is still exactly symmetric with the rigid heave ``m_a' L``."""
    built = _cantilever(n_elem=1, L=1.5)
    try:
        element = built["elements"][0]
        model = AddedMass(mass_per_length=2.5, midchord=(0.0, 0.0))
        obj = element_added_mass(element, built["coordinates"][0], built["coordinates"][1], model)
        heave = np.zeros(obj.M_a.shape[0])
        heave[[2, 8]] = 1.0
        assert heave @ obj.M_a @ heave == pytest.approx(2.5 * 1.5, rel=1e-13)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


# --- EL-004: a heave direction that turns over between neighbours is refused ------------------


def _plate_settings(**extra):
    plate = _plate()
    return {"added_mass": {"model": "matrix", "span_m": plate["span_m"], "heave_kg": plate["heave_kg"], **extra}}


def test_el004_flipped_chord_directions_are_refused():
    """EL-004. ``chord_direction`` flipped between neighbouring elements turned the heave over,
    so one matrix cancelled water instead of adding it (5-chord plate, 10 elements: first flap
    2.52 Hz in water against 1.86 Hz). Refused now."""
    built = _cantilever(n_elem=10, L=LENGTH, rho=STEEL, section_values=PLATE)
    try:
        _, M, _ = _assembled(built)
        flipped = [(0.0, 1.0) if k % 2 == 0 else (0.0, -1.0) for k in range(10)]
        with pytest.raises(ValueError, match="heave direction turns over between elements 0 and 1"):
            _add(built, _plate_settings(chord_direction=flipped), M)
        _add(built, _plate_settings(chord_direction=(0.0, -1.0)), M)  # the same way everywhere: fine
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_el004_backward_elements_with_heave_along_y_are_refused():
    """EL-004. An element numbered backwards has its local ``y`` turned over, so with
    ``heave_local_axis = y`` its heave pointed the other way. Refused now; with heave along ``z``
    (unchanged by the reversal) and no offset along the chord it is fine."""
    built = _cantilever(n_elem=10, L=LENGTH, rho=STEEL, section_values=PLATE, reversed_elements=(3, 4, 5))
    try:
        _, M, _ = _assembled(built)
        with pytest.raises(ValueError, match="heave direction turns over between elements 2 and 3"):
            _add(built, _plate_settings(heave_local_axis="y"), M)
        with pytest.raises(ValueError, match="chord direction turns over between elements 2 and 3"):
            _add(built, _plate_settings(midchord=(0.0, 0.02)), M)
        _add(built, _plate_settings(), M)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_el004_backward_elements_give_the_same_matrix_when_accepted():
    """The accepted case (heave along ``z``, mid-chord offset flapwise only) gives the forward
    mesh's flap frequencies. Tolerance 1e-9: the same matrix in another element order."""
    freqs = []
    for rev in ((), (3, 4, 5)):
        built = _cantilever(n_elem=10, L=LENGTH, rho=STEEL, section_values=PLATE, reversed_elements=rev)
        try:
            K, M, ndof = _assembled(built)
            M_w, _ = _add(built, _plate_settings(midchord=(0.01, 0.0)), M)
            freqs.append(_flap_frequencies(K, M_w.toarray(), ndof))
        finally:
            shutil.rmtree(built["temp"], ignore_errors=True)
    np.testing.assert_allclose(freqs[1], freqs[0], rtol=1e-9)


# --- Edgewise added mass (with model = matrix only) ----------------------------------------


def _one_station(**extra):
    """A matrix model with no heave water (one station, zero matrix) and the given extras."""
    return {"added_mass": {"model": "matrix", "span_m": [1.0], "heave_kg": [[0.0]], **extra}}


@pytest.mark.parametrize("midchord, chord_direction", [((0.02, 0.01), None), ((0.03, -0.01), (0.3, 1.0))])
def test_equations_edgewise_is_the_strip_operator_along_the_chord(midchord, chord_direction):
    """Equations. The edgewise matrix is the strip operator with the heave direction turned onto
    the chord: ``strip_heave`` with ``mass_per_length = m_e'`` and its normal along ``t`` (with
    no ``chord_direction``, ``heave_local_axis = y``; otherwise the chord turned by a right angle,
    ``(X, Y) -> (-Y, X)``) gives the same ``M_a``. Reference: ``element_added_mass``. Tolerance 1e-12
    of the largest entry: the same quadrature, round-off only."""
    built = _cantilever(n_elem=4, L=2.0)
    try:
        _, M, ndof = _assembled(built)
        m_e = 1.7
        M_m, _ = _add(built, _one_station(edgewise_mass_per_length=m_e, midchord=midchord,
                                          chord_direction=chord_direction), M)
        if chord_direction is None:
            strip = {"model": "strip_heave", "mass_per_length": m_e, "midchord": midchord,
                     "heave_local_axis": "y"}
        else:
            X, Y = chord_direction
            strip = {"model": "strip_heave", "mass_per_length": m_e, "midchord": midchord,
                     "chord_direction": (-Y, X)}
        M_s, _ = _add(built, {"added_mass": strip}, M)
        ref = M_s.toarray() - M
        np.testing.assert_allclose(M_m.toarray() - M, ref, rtol=0.0, atol=1e-12 * np.abs(ref).max())
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_equations_edgewise_rigid_motions():
    """Equations. A rigid edgewise translation carries ``m_e' L``; with the mid-chord ``X`` off the
    axis (flapwise), a rigid twist moves it along the chord by ``X`` and carries ``m_e' L X^2``.
    Reference: the kinetic energy. Tolerance 1e-12 relative: round-off only."""
    built = _cantilever(n_elem=5, L=2.0)
    try:
        _, M, ndof = _assembled(built)
        m_e, X = 2.5, 0.04
        M_w, _ = _add(built, _one_station(edgewise_mass_per_length=m_e, midchord=(X, 0.0)), M)
        M_a = M_w.toarray() - M
        edge = np.zeros(ndof)
        edge[1::6] = 1.0  # heave along z, so the chord is along y
        twist = np.zeros(ndof)
        twist[3::6] = 1.0
        assert edge @ M_a @ edge == pytest.approx(m_e * 2.0, rel=1e-12)
        assert twist @ M_a @ twist == pytest.approx(m_e * 2.0 * X**2, rel=1e-12)
        flap = np.zeros(ndof)
        flap[2::6] = 1.0
        assert abs(flap @ M_a @ edge) <= 1e-12 * m_e * 2.0
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def _edge_frequencies(K, M, ndof, n=3):
    free = np.array([i for i in range(6, ndof) if i % 6 in (1, 5)])  # v, theta_z; root clamped
    return np.sqrt(sla.eigh(K[np.ix_(free, free)], M[np.ix_(free, free)], eigvals_only=True)[:n])


def test_equations_uniform_cantilever_edgewise_frequencies_fall_by_the_mass_ratio():
    """Equations. A uniform cantilever's edgewise frequencies in water are ``sqrt(m / (m + m_e'))``
    of those in air, every mode. Reference: closed form for a beam whose mass is all in its
    translation. Tolerance 1e-5 relative: the section's own rotary inertia ``rho I_z`` takes no
    water, and with ``I_z / A = 1e-6 m^2`` it moves the first three ratios by 2e-7, 1.5e-6 and
    3.6e-6 here (a hundred times that at ``I_z / A = 1e-4``, so the rotary term is the cause)."""
    built = _cantilever(n_elem=20, L=2.0, section_values={"I_z": 1.0e-8})
    try:
        K, M, ndof = _assembled(built)
        m = 7850.0 * 0.01
        m_e = 0.6 * m
        M_w, _ = _add(built, _one_station(edgewise_mass_per_length=m_e), M)
        ratio = _edge_frequencies(K, M_w.toarray(), ndof) / _edge_frequencies(K, M, ndof)
        np.testing.assert_allclose(ratio, np.sqrt(m / (m + m_e)), rtol=1e-5)
        flap_air, flap_wet = _flap_frequencies(K, M, ndof), _flap_frequencies(K, M_w.toarray(), ndof)
        np.testing.assert_allclose(flap_wet, flap_air, rtol=1e-12)  # no heave water given
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_equations_a_round_section_vibrates_alike_in_every_direction():
    """Equations. A round section (``I_y = I_z``) with the same water normal to and along the
    chord, the heave as diagonal strip masses at the Gauss points and ``m_e' = m_a'``, has the
    same flap and edge frequencies. Reference: symmetry. Tolerance 1e-9 relative: round-off of two
    eigen solves."""
    built = _cantilever(n_elem=6, L=2.0)  # I_y = I_z = 1e-6
    try:
        K, M, ndof = _assembled(built)
        m_a = 30.0
        span, weight = _gauss_stations(built)
        M_w, _ = _add(built, {"added_mass": {"model": "matrix", "span_m": span,
                                             "heave_kg": np.diag(m_a * weight),
                                             "edgewise_mass_per_length": m_a}}, M)
        Mw = M_w.toarray()
        np.testing.assert_allclose(_edge_frequencies(K, Mw, ndof), _flap_frequencies(K, Mw, ndof), rtol=1e-9)
        assert _flap_frequencies(K, Mw, ndof)[0] < _flap_frequencies(K, M, ndof)[0]
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_numerics_edgewise_at_stations_is_linear_along_the_span_and_semi_definite():
    """Numerics. Values at stations are linear between them along the arc length: a rigid edge
    translation carries ``int m_e'(s) ds`` (exact with 4 Gauss points where ``m_e'`` is linear in
    each element, here with the stations on nodes, 1e-12). The result is exactly symmetric and positive semi-definite,
    and zero is the same as none."""
    built = _cantilever(n_elem=4, L=2.0)
    try:
        _, M, ndof = _assembled(built)
        at, values = np.array([0.0, 1.0, 2.0]), np.array([2.0, 1.0, 0.2])
        M_a = _add(built, _one_station(edgewise_span_m=at, edgewise_mass_per_length=values), M)[0].toarray() - M
        edge = np.zeros(ndof)
        edge[1::6] = 1.0
        assert edge @ M_a @ edge == pytest.approx(np.trapezoid(values, at), rel=1e-12)
        assert np.abs(M_a - M_a.T).max() == 0.0
        lam = np.linalg.eigvalsh(M_a)
        assert lam[0] >= -1e-12 * lam[-1]
        assert np.array_equal(_add(built, _one_station(edgewise_mass_per_length=0.0), M)[0].toarray(),
                              _add(built, _one_station(), M)[0].toarray())
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


@pytest.mark.parametrize("change, match", [
    ({"edgewise_mass_per_length": -1.0}, "edgewise_mass_per_length must be"),
    ({"edgewise_mass_per_length": np.nan}, "edgewise_mass_per_length must be"),
    ({"edgewise_mass_per_length": [[1.0]]}, "edgewise_mass_per_length must be"),
    ({"edgewise_mass_per_length": [1.0, 2.0, 1.0]}, "no edgewise_span_m"),
    ({"edgewise_mass_per_length": [1.0, 2.0], "edgewise_span_m": [0.0, 1.0, 2.0]}, "one station per value"),
    ({"edgewise_mass_per_length": [1.0, 2.0], "edgewise_span_m": [2.0, 0.0]}, "strictly increasing"),
    ({"edgewise_mass_per_length": 1.0, "edgewise_span_m": [0.0, 2.0]}, "one value covers the whole beam"),
    ({"edgewise_span_m": [0.0, 2.0]}, "goes with edgewise_mass_per_length"),
])
def test_bad_edgewise_input_is_refused(change, match):
    with pytest.raises(ValueError, match=match):
        added_mass_matrix_from_settings({"added_mass": {**_good(), **change}})


@pytest.mark.parametrize("cfg", [
    {"model": "strip_heave", "mass_per_length": 2.0, "edgewise_mass_per_length": 0.5},
    {"edgewise_mass_per_length": 0.5},
])
def test_edgewise_with_strips_is_refused(cfg):
    with pytest.raises(ValueError, match="edgewise_mass_per_length goes with model = matrix"):
        added_mass_matrix_from_settings({"added_mass": cfg})
    with pytest.raises(ValueError, match="edgewise_mass_per_length goes with model = matrix"):
        added_mass_per_element({"added_mass": cfg}, 4)


def test_edgewise_stations_must_cover_the_beam():
    built = _cantilever(n_elem=4, L=2.0)
    try:
        _, M, _ = _assembled(built)
        with pytest.raises(ValueError, match="must cover the beam"):
            _add(built, _one_station(edgewise_span_m=[0.0, 1.5], edgewise_mass_per_length=[1.0, 1.0]), M)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_eigen_job_reads_edgewise_with_the_matrix(tmp_path):
    """End to end. The parser reads ``edgewise_mass_per_length``; the job writes it with the model,
    and no frequency rises while some fall (``M_a`` is positive semi-definite)."""
    xg, wg = np.polynomial.legendre.leggauss(4)
    span = np.concatenate([e * 0.5 + 0.25 * (1.0 + xg) for e in range(4)])
    weight = np.tile(0.25 * wg, 4)

    def write(path):
        np.savez(path, span_m=span, heave_kg=np.diag(4.0 * weight))

    block = "\n[AddedMass]\nmodel = matrix\nmatrix_file = plate.npz\n"
    _, f_flap = _run_job(tmp_path, "job_flap", block, {"plate.npz": write})
    res, f_both = _run_job(tmp_path, "job_edge", block + "edgewise_mass_per_length = 1.5\n", {"plate.npz": write})
    np.testing.assert_array_less(f_both - 1e-12, f_flap)
    assert np.any(f_both < f_flap - 1e-9)
    text = (res / "primary_results" / "added_mass" / "added_mass_model.txt").read_text(encoding="utf-8")
    assert "edgewise_mass_per_length = 1.5" in text and "edgewise:" in text


# --- JI-001, JI-002, EL-005: edgewise input that was taken silently ------------------------------


def _write_npz(path, **arrays):
    np.savez(path, span_m=[1.0], heave_kg=[[0.0]], **arrays)


def test_ji001_edgewise_values_in_matrix_file_are_read(tmp_path):
    """JI-001. ``edgewise_mass_per_length`` in ``matrix_file`` was ignored without a warning,
    and the settings file took one number only, so a tapered blade could not be described.
    Both now come from the file, with their stations, and give the Python input's matrix
    (tolerance 0: the same arrays)."""
    built = _cantilever(n_elem=4, L=2.0)
    try:
        _, M, _ = _assembled(built)
        at, values = np.array([0.0, 2.0]), np.array([2.0, 0.5])
        _write_npz(tmp_path / "plate.npz", edgewise_span_m=at, edgewise_mass_per_length=values)
        from_file = _add(built, {"added_mass": {"model": "matrix", "matrix_file": str(tmp_path / "plate.npz")}}, M)
        from_python = _add(built, _one_station(edgewise_span_m=at, edgewise_mass_per_length=values), M)
        assert np.array_equal(from_file[0].toarray(), from_python[0].toarray())
        assert not np.array_equal(from_file[0].toarray(), M)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


@pytest.mark.parametrize("arrays, match", [
    ({"edgewise_kg_per_m": [1.0, 1.0]}, "which 1d-fem does not read"),
    ({"edgewise_mass_per_length": [1.0, 1.0, 1.0, 1.0]}, "no edgewise_span_m"),
])
def test_ji001_a_matrix_file_with_arrays_that_are_not_read_is_refused(tmp_path, arrays, match):
    _write_npz(tmp_path / "plate.npz", **arrays)
    with pytest.raises(ValueError, match=match):
        added_mass_matrix_from_settings({"added_mass": {"model": "matrix", "matrix_file": str(tmp_path / "plate.npz")}})


def test_ji001_edgewise_in_the_file_and_the_settings_is_refused(tmp_path):
    _write_npz(tmp_path / "plate.npz", edgewise_mass_per_length=1.0)
    with pytest.raises(ValueError, match="give it once"):
        added_mass_matrix_from_settings({"added_mass": {"model": "matrix", "matrix_file": str(tmp_path / "plate.npz"),
                                                        "edgewise_mass_per_length": 1.0}})


def test_ji002_values_per_station_are_not_taken_per_element():
    """JI-002. bem gives values per station; with as many stations as elements they were taken
    for one value per element, unnoticed. Values without their stations are refused now (4
    elements, 4 values). With their stations at 0, 2/3, 4/3 and 2 m they sit there: on 6
    elements, whose nodes hold the stations, a rigid edge translation carries their trapezoidal
    integral, 3.0 kg, exactly (1e-12); taken one per 0.5 m element they gave 3.5 kg."""
    values = np.array([4.0, 1.0, 1.0, 1.0])
    built = _cantilever(n_elem=4, L=2.0)
    try:
        _, M, _ = _assembled(built)
        with pytest.raises(ValueError, match="no edgewise_span_m"):
            _add(built, _one_station(edgewise_mass_per_length=values), M)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)
    built = _cantilever(n_elem=6, L=2.0)
    try:
        _, M, ndof = _assembled(built)
        at = np.linspace(0.0, 2.0, 4)
        M_a = _add(built, _one_station(edgewise_span_m=at, edgewise_mass_per_length=values), M)[0].toarray() - M
        edge = np.zeros(ndof)
        edge[1::6] = 1.0
        assert edge @ M_a @ edge == pytest.approx(3.0, rel=1e-12)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_el005_sections_turned_in_their_elements_warn_without_a_chord_direction(monkeypatch):
    """EL-005. With the twist in the section tables and none in the element frames, the
    elements' own axes are not the chord's, and the added mass went along them silently. A
    section whose mass principal axes are turned by more than 5 degrees in its element now
    warns when no chord_direction is given; with one, it does not."""
    built = _cantilever(n_elem=4, L=2.0)
    try:
        _, M, _ = _assembled(built)
        turn = np.radians(40.0)
        i_y, i_z = 1.0e-4, 1.0e-2  # a plate: little inertia about the chord
        c, s = np.cos(turn), np.sin(turn)
        Ms = np.diag([1.0, 1.0, 1.0, i_y + i_z, 0.0, 0.0])
        Ms[4, 4], Ms[5, 5] = c * c * i_y + s * s * i_z, s * s * i_y + c * c * i_z
        Ms[4, 5] = Ms[5, 4] = (i_z - i_y) * s * c
        class Turned:  # the section tables of a twisted section, in untwisted element axes
            def mass_matrix(self):
                return Ms

        monkeypatch.setattr(type(built["elements"][0]), "section_analysis", property(lambda self: Turned()))
        with pytest.warns(UserWarning, match="turned in them by up to 40.0 degrees"):
            _add(built, _one_station(edgewise_mass_per_length=1.0), M)
        with warnings_as_errors():
            _add(built, _one_station(edgewise_mass_per_length=1.0, chord_direction=(np.sin(turn), np.cos(turn))), M)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def test_el005_untwisted_plate_sections_do_not_warn():
    built = _steel_plate(4)
    try:
        _, M, _ = _assembled(built)
        with warnings_as_errors():
            _add(built, _one_station(edgewise_mass_per_length=1.0), M)
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)


def warnings_as_errors():
    import warnings

    ctx = warnings.catch_warnings()

    class _Ctx:
        def __enter__(self):
            ctx.__enter__()
            warnings.simplefilter("error", UserWarning)

        def __exit__(self, *exc):
            return ctx.__exit__(*exc)

    return _Ctx()
