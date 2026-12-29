"""The IEA 15 MW section comparison (validation/iea15mw_sections) runs where the blade data is.

A run check only: numbers computed from the blade data, and bounds that would give them away,
stay out of this file. The comparisons themselves are tested on public sections in
``tests/test_blade_section_models.py``.
"""

import importlib.util
import os

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")
pytestmark = pytest.mark.private_data

ROOT = os.path.join(os.path.dirname(__file__), "..")
RUN = os.path.join(ROOT, "validation", "iea15mw_sections", "run.py")


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def iea():
    """The validation module; skipped without the private blade data checkout."""
    blades = _load(os.path.join(ROOT, "examples", "_shared", "private_data.py"), "private_data_locator")
    try:
        blades.catalogue_input("iea15", "precomp_sections")
    except blades.PrivateDataUnavailable as exc:
        pytest.skip(str(exc))
    return _load(RUN, "iea15mw_sections_run")


@pytest.mark.parametrize("station", [0, 6, 20])
def test_every_station_runs(iea, tmp_path, station):
    s = iea.main(stations=(station,), plot=False, out_dir=str(tmp_path))["stations"][str(station)]
    assert "solid_2d_error" not in s
    for model in ("thin_walled", "solid_2d"):
        assert all(np.isfinite(s[model][q]) and s[model][q] > 0.0 for q in iea.QUANTITIES), model


def test_summary_conventions(iea):
    K6 = np.diag([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    out = iea.summary_1dfem(K6, (0.0, 0.0), (0.0, 0.0), 1.0)
    assert (out["EA"], out["EI_flap"], out["EI_edge"], out["GJ"]) == pytest.approx((1.0, 2.0, 3.0, 6.0))
