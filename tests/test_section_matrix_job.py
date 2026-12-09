"""Sections given as 6 x 6 stiffness and mass tables (``section_matrix.txt``)."""

from __future__ import annotations

import csv
import glob
import logging
import os
import shutil
import sys
import tempfile

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "examples", "_shared"))

import thin_walled_jobs as common  # noqa: E402

from onedfem.pre_processing.parsing.section_matrix_parser import (  # noqa: E402
    format_section_matrix_file,
    parse_section_matrix_file,
)

pytest.importorskip("anisotropic_section_model.section_analysis")
from anisotropic_section_model import axes  # noqa: E402
from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from onedfem.sections import from_provider  # noqa: E402

N_EL, LENGTH = 6, 3.0
CF = common.Material(135e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1550.0)
# an unbalanced, off-centre box: every coupling, centres away from the beam axis
SECTION = common.SectionSpec(
    points={1: (-0.08, -0.07), 2: (0.22, -0.07), 3: (0.22, 0.05), 4: (-0.08, 0.05)},
    walls=[(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 3), (4, 4, 1, 2)],
    materials={1: CF},
    laminates={1: [(1, 30, 1e-3), (1, 30, 1e-3), (1, 0, 1e-3)], 2: [(1, 45, 1.5e-3), (1, -45, 1.5e-3)],
               3: [(1, -20, 2e-3), (1, 0, 2e-3)]},
)
TIP = [2e3, 3e3, -4e3, 500.0, 200.0, -300.0]
_WORK = tempfile.mkdtemp()


def teardown_module(module):
    shutil.rmtree(_WORK, ignore_errors=True)


def _tables(frame="engine"):
    an = common.build_analysis(SECTION)
    sa = SectionAnalysis.from_thin_walled(an)
    K, M = an.stiffness, from_provider(sa).mass_matrix()      # the solver's and 1d-fem's beam axes
    if frame in ("swapped", "beamdyn"):
        K = axes.from_engine(K)            # frame B, BeamDyn's blade frame
        props = an.mass_properties
        M = axes.mass_matrix(props)
        M[5, 5] = props["I_p"]
        if frame == "swapped":              # the swapped order
            K, M = axes.to_swapped(K), axes.to_swapped(M)
    return K, M


def _run(name, kind, table=None, precurvature=None, n_el=N_EL):
    """One cantilever job; ``table`` replaces the thin-walled section by its tables in that frame."""
    from onedfem.workflow_orchestrator.run_job import process_job

    spec = common.CantileverSpec(LENGTH, n_el, "LinearTimoshenkoBeamElement3D", SECTION, TIP)
    job = os.path.join(_WORK, "jobs", name)
    common.write_job(job, spec)
    common.write_supports(job, spec)
    if table is not None:
        os.remove(os.path.join(job, "laminate.txt"))
        os.remove(os.path.join(job, "section_geometry.txt"))
        K, M = _tables(table)
        with open(os.path.join(job, "section_matrix.txt"), "w", encoding="utf-8") as f:
            f.write(format_section_matrix_file({1: (table, K, M)}))
    if precurvature is not None:
        with open(os.path.join(job, "precurvature.txt"), "w", encoding="utf-8") as f:
            f.write("[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n")
            f.writelines(f"{e} {precurvature[0]} {precurvature[1]} {precurvature[2]}\n" for e in range(n_el))
    if kind == "eigen":
        with open(os.path.join(job, "simulation_settings.txt"), "w", encoding="utf-8") as f:
            f.write("[Simulation]\n[Type]\neigen\n\n[Solver]\ntype = direct\n\n[Eigen]\nnum_modes = 6\n")
    res = common.results_dir(os.path.join(_WORK, "results", name))
    logging.disable(logging.WARNING)
    try:
        process_job(job, res, {}, {}, force_serial=True, max_processes_per_job=1)
    finally:
        logging.disable(logging.NOTSET)
    if kind == "static":
        with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="", encoding="utf-8") as f:
            return np.array([float(r[1]) for r in list(csv.reader(f))[1:]])
    return _frequencies(res)


def _frequencies(res):
    paths = glob.glob(os.path.join(res, "**", "*_frequencies.txt"), recursive=True)
    assert paths, f"no frequency file under {res}"
    return np.loadtxt(paths[0])


def test_round_trip_of_the_file(tmp_path):
    K, M = _tables("beamdyn")
    p = tmp_path / "section_matrix.txt"
    p.write_text(format_section_matrix_file({4: ("beamdyn", K, M), 5: ("engine", K, None)}), encoding="utf-8")
    out = parse_section_matrix_file(str(p))
    assert out[4][0] == "beamdyn" and out[5][2] is None
    np.testing.assert_array_equal(out[4][1], K)
    np.testing.assert_array_equal(out[4][2], M)


def test_malformed_files_are_refused(tmp_path):
    K, M = _tables()
    text = format_section_matrix_file({1: ("engine", K, M)})
    p = tmp_path / "section_matrix.txt"
    p.write_text(text.replace("1 engine mass 6", "1 public mass 6"), encoding="utf-8")
    with pytest.raises(ValueError, match="two frames"):
        parse_section_matrix_file(str(p))
    p.write_text("\n".join(ln for ln in text.splitlines() if "stiffness 3" not in ln), encoding="utf-8")
    with pytest.raises(ValueError, match="rows 1 to 6"):
        parse_section_matrix_file(str(p))


@pytest.mark.parametrize("frame", ["engine", "swapped", "beamdyn"])
def test_table_section_gives_the_thin_walled_static_response(frame):
    ref = _run("static_tw", "static")
    tab = _run(f"static_{frame}", "static", table=frame)
    np.testing.assert_allclose(tab, ref, rtol=1e-8, atol=1e-10 * np.abs(ref).max())


def test_table_section_gives_the_thin_walled_frequencies():
    ref = _run("eigen_tw", "eigen")
    tab = _run("eigen_tab", "eigen", table="beamdyn")
    assert ref.size == 6 and np.all(ref > 0)
    np.testing.assert_allclose(tab, ref, rtol=1e-6, atol=2e-6)   # written to 6 decimals


def test_twisted_elements_keep_the_tables_as_given():
    """Pretwist adds no helical-fibre coupling to a table: the tables are complete."""
    a = _run("static_tab_twist", "static", table="engine", precurvature=(0.05, 0.0, 0.0))
    assert np.all(np.isfinite(a))


def test_public_frame_is_the_deprecated_name_of_swapped(tmp_path):
    """``public`` still reads as ``swapped`` (the same section), with a ``DeprecationWarning``;
    the writer writes ``swapped``."""
    from onedfem.pre_processing.parsing.section_matrix_parser import format_section_matrix_file, frame_name

    K, M = _tables("swapped")
    new = tmp_path / "swapped.txt"
    new.write_text(format_section_matrix_file({1: ("swapped", K, M)}), encoding="utf-8")
    old = tmp_path / "public.txt"
    old.write_text(new.read_text(encoding="utf-8").replace(" swapped ", " public "), encoding="utf-8")
    assert " public " in old.read_text(encoding="utf-8")
    with pytest.warns(DeprecationWarning, match="'public' is deprecated"):
        got = parse_section_matrix_file(str(old))
    ref = parse_section_matrix_file(str(new))
    assert got[1][0] == ref[1][0] == "swapped"
    np.testing.assert_array_equal(got[1][1], ref[1][1])
    np.testing.assert_array_equal(got[1][2], ref[1][2])
    with pytest.warns(DeprecationWarning):
        text = format_section_matrix_file({1: ("public", K, M)})
    assert " public " not in text and " swapped " in text
    with pytest.warns(DeprecationWarning):
        assert frame_name("PUBLIC") == "swapped"
    with pytest.raises(ValueError, match="frame must be one of"):
        frame_name("blade")
