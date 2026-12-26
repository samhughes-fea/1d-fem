"""Smoke tests of examples/blade/11_blade_section_2d."""

import importlib.util
import os

import pytest

pytest.importorskip("implicit_geometry_kernel")
pytestmark = pytest.mark.private_data

ROOT = os.path.join(os.path.dirname(__file__), "..")


def _skip_without_private_data():
    """The blade examples read the IEA 15 MW stations from the private blade data checkout."""
    spec = importlib.util.spec_from_file_location(
        "private_data_locator", os.path.join(ROOT, "examples", "_shared", "private_data.py"))
    blades = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(blades)
    try:
        blades.catalogue_input("iea15", "precomp_sections")
    except blades.PrivateDataUnavailable as exc:
        pytest.skip(str(exc), allow_module_level=True)


_skip_without_private_data()


def _load(rel, name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, *rel.split("/")))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_blade_section_2d_example(tmp_path):
    mod = _load("examples/blade/11_blade_section_2d/run.py", "blade_section_2d_run")
    s = mod.main(plot=False, out_dir=str(tmp_path))
    # caps: the 2D section holds less carbon than the thin-walled caps, so a little more stress
    assert 0.01 < s["cap_sigma_xx"]["difference"] < 0.05
    w = s["max_interface_shear"]
    assert w is not None and 2e6 < abs(w["tau_xn"]) < 2e7
    assert any(lab.startswith("shear_web") for lab in w["labels"])      # the web's foot beside the cap's end
    assert s["panel"]["n_elements"] == 8          # four plies, two rows each
    assert os.path.exists(tmp_path / "summary.json")
