"""Smoke tests of examples/blade/11_blade_section_2d."""

import importlib.util
import json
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


@pytest.fixture(scope="module")
def example(tmp_path_factory):
    out = tmp_path_factory.mktemp("blade_section_2d")
    mod = _load("examples/blade/11_blade_section_2d/run.py", "blade_section_2d_run")
    return mod.main(plot=False, out_dir=str(out)), out


@pytest.fixture(scope="module")
def bounds():
    """The expected ranges, ``{name: [low, high]}``. They follow from the blade data, so they are
    kept beside it (catalogue format ``section_stress_bounds``) and never in this repository."""
    blades = _load("examples/_shared/private_data.py", "private_data_locator")
    try:
        path = blades.catalogue_input("iea15", "section_stress_bounds")
    except blades.PrivateDataUnavailable as exc:
        pytest.skip(f"no bounds for example 11's stresses: {exc}")
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def test_blade_section_2d_example(example):
    s, out = example
    w = s["max_interface_shear"]
    assert w is not None
    assert any(lab.startswith("shear_web") for lab in w["labels"])      # the web's foot beside the cap's end
    assert s["panel"]["n_elements"] == 8          # four plies, two rows each
    assert os.path.exists(out / "summary.json")


def test_blade_section_2d_stresses_are_in_their_bounds(example, bounds):
    s, _ = example
    low, high = bounds["cap_sigma_xx_difference"]
    assert low < s["cap_sigma_xx"]["difference"] < high
    low, high = bounds["max_interface_shear_tau_xn"]
    assert low < abs(s["max_interface_shear"]["tau_xn"]) < high
