"""EX-010: example 30's shear check compares like with like on a pretwisted element.

The check sets the mean shear of the two Gauss points either side of an element's centre beside the
statics. Those two points lie in two sub-elements whose frames the pretwist turns apart, so the
statics must be taken at the same two points, each in its own sub-element's frame. Here every Gauss
point is given the exact statics in its own frame (what a right beam returns), so the example's
check must match it to round-off. Before the fix the check took the statics in one frame and was
off by about half a sub-element's turn times the flap shear (6 % here).

Kind: numerics (the example's check against exact statics). Reference: the example's own statics.
Tolerance: 1e-9 relative, round-off only, since both sides are the same statics.
"""

import importlib.util
import os
import sys

import numpy as np
import pytest

from onedfem.pre_processing.element_library.framed_element import DEFAULT_SUB_ELEMENTS

ROOT = os.path.join(os.path.dirname(__file__), "..")


def _example(monkeypatch):
    """The example's module, with the blade file's path stubbed: these checks read no blade data."""
    monkeypatch.syspath_prepend(os.path.join(ROOT, "examples", "_shared"))
    import private_data

    monkeypatch.setattr(private_data, "catalogue_input", lambda key, fmt, *a, **k: os.devnull)
    monkeypatch.delitem(sys.modules, "ex30_run_shear_frames", raising=False)
    path = os.path.join(ROOT, "examples", "blade", "30_iea15_blade_ply_failure", "run.py")
    spec = importlib.util.spec_from_file_location("ex30_run_shear_frames", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("pretwist", [0.2, -0.2])
def test_shear_check_uses_each_gauss_points_own_frame(pretwist, monkeypatch):
    ex = _example(monkeypatch)
    m = DEFAULT_SUB_ELEMENTS
    n_el, length = 4, 2.0
    axis = np.c_[np.linspace(0.0, length, n_el + 1), np.zeros(n_el + 1), np.zeros(n_el + 1)]
    k_twist = np.full(n_el, pretwist)
    # 1 kN edge and 10 kN flap per metre over the last 2 cm: nearly a tip load, in fixed axes.
    z = np.array([0.0, length - 0.02, length - 0.01, length])
    load = {"z": z.tolist(), "q_y": [0.0, 0.0, 1.0e5, 1.0e5], "q_z": [0.0, 0.0, 1.0e6, 1.0e6]}

    element = 0
    a, b = axis[element, 0], axis[element + 1, 0]
    h = (b - a) / m
    gp = 0.5 / np.sqrt(3.0)
    gauss = []
    for s in range(m):
        for xi in (0.5 - gp, 0.5 + gp):
            x = a + (s + xi) * h
            gauss.append({"element": element, "x": x, **ex.statics(load, axis, k_twist, element, x)})

    out = ex.sampled(gauss, load, axis, k_twist, element)
    for q in ("Vy", "Vz", "N"):
        assert out[f"hand_{q}"] == pytest.approx(out[q], rel=1e-9, abs=1e-6), q
    # The check is not trivial: the two Gauss points' edge shears differ by the frames' turn.
    pair = sorted(gauss, key=lambda r: r["x"])[m - 1:m + 1]
    assert abs(pair[0]["Vy"] - pair[1]["Vy"]) > 0.05 * abs(out["Vy"])
