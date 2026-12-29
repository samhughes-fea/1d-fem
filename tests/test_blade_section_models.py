"""The thin-walled and 2D models of blade-like sections against each other and a 3D solid.

Public inputs only (``verification/blade_section_prism/sections.py``): a circular tube, a
NACA 0024 section with carbon caps between two webs, and the same section with skins so thick
that they close on each other well before the trailing edge. The geometry kernel cuts and
meshes them. The solid references (``reference_*.json`` there) are CalculiX ``C3D20R`` prisms
of the same 2D meshes. Results: ``verification/blade_section_prism/README.md``.
"""

from __future__ import annotations

import functools
import importlib.util
import json
import math
import os

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")
pytest.importorskip("anisotropic_section_model")

FOLDER = os.path.join(os.path.dirname(__file__), "..", "verification", "blade_section_prism")


def _load():
    spec = importlib.util.spec_from_file_location("blade_section_prism_sections", os.path.join(FOLDER, "sections.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


S = _load()


@functools.lru_cache(maxsize=None)
def _built(name: str):
    """The thin-walled geometry, the 2D mesh and both 6 x 6 stiffnesses of a section."""
    geometry, mesh = S.build(name)
    return geometry, mesh, np.asarray(geometry.analysis().stiffness), S.solid(mesh)


def _prism(case: str) -> np.ndarray:
    with open(os.path.join(FOLDER, f"reference_{case}.json"), encoding="utf-8") as f:
        return np.array(json.load(f)["K"])


def test_tube_models_agree_with_the_closed_form():
    _, _, thin, solid = _built("tube")
    outer, inner = 0.5, 0.5 - S.TUBE_T
    area, inertia = math.pi * (outer**2 - inner**2), math.pi / 4 * (outer**4 - inner**4)
    exact = dict(zip(S.QUANTITIES, (S.ISO_E * area, S.ISO_E * inertia, S.ISO_E * inertia,
                                    S.ISO_E / (2 * (1 + S.ISO_NU)) * 2 * inertia)))
    for q, value in exact.items():
        assert S.quantities(solid)[q] == pytest.approx(value, rel=1e-4), q     # a polygonal outline
        assert S.quantities(thin)[q] == pytest.approx(value, rel=1e-3), q      # and no t^2 term in EI


def test_tube_2d_section_is_the_solid_prism():
    """Every term of the 6 x 6, relative to the geometric mean of its diagonals."""
    solid = _built("tube")[3]
    scale = np.sqrt(np.outer(np.diag(solid), np.diag(solid)))
    assert np.abs((_prism("tube") - solid) / scale).max() < 1e-4


@pytest.mark.parametrize("name", ["spar", "thick_skin"])
def test_2d_and_thin_walled_sections_agree_with_the_carbon_matched(name):
    """The 2D caps end on the webs' inner faces and the thin-walled ones on the webs' mid-lines, so
    the 2D section holds less carbon and is softer; with its carbon scaled to match, they agree."""
    geometry, mesh, thin, solid = _built(name)
    ratio = S.carbon_area_thin_walled(geometry) / S.carbon_area_2d(mesh)
    assert 1.01 < ratio < 1.02                                       # a 4 mm web on a 0.3 m cap
    reference = S.quantities(thin)
    for q in ("EA", "EI_flap"):
        assert -0.02 < S.quantities(solid)[q] / reference[q] - 1.0 < -0.005, q
    matched = S.quantities(S.solid(S.build(name, cap_scale=ratio)[1]))
    for q, tol in (("EA", 0.003), ("EI_flap", 0.003), ("EI_edge", 0.01), ("GJ", 0.025)):
        assert matched[q] == pytest.approx(reference[q], rel=tol), q


def test_prism_tends_to_the_2d_section_as_its_ends_move_away():
    """The 2D section warps freely; a prism's clamped root and rigid tip restrain the warping, which
    stiffens a short one in shear and torsion most of all, and hardly a long one."""
    free = np.diag(np.linalg.inv(_built("spar")[3]))
    short, long = (free / np.diag(np.linalg.inv(_prism(f"spar_{n}"))) for n in ("short", "long"))
    assert np.all(short[3:5] > 1.08) and short[5] > 1.03             # both shears, torsion
    assert np.abs(long - 1.0).max() < 0.02
    assert np.all(np.abs(long[3:] - 1.0) < 0.5 * np.abs(short[3:] - 1.0))
