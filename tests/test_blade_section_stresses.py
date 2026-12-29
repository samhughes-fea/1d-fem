"""Cap stress and interlaminar shear of a public blade-like section.

The ``spar`` section of ``verification/blade_section_prism/sections.py`` (NACA 0024, carbon caps
between two foam webs) under a flapwise shear, its moment and a torque. Three kinds of check:

- code to code: the 2D section against a CalculiX ``C3D20`` prism of the same mesh
  (``reference_spar_stress.json``);
- numerics: the 2D section against the thin-walled one, both from the section provider;
- numerics: the 2D section against itself on a finer mesh.

A cap ends at the foot of a web, a corner between three materials where the elastic shear stress
is singular: its peak grows with every refinement and is no reference. So the interlaminar
shear is compared only away from the caps' ends by more than twice the cap's thickness.
"""

from __future__ import annotations

import functools
import importlib.util
import json
import os

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")
pytest.importorskip("anisotropic_section_model")

from anisotropic_section_model.solid.elements import shape  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery  # noqa: E402

ROOT = os.path.join(os.path.dirname(__file__), "..")
FOLDER = os.path.join(ROOT, "verification", "blade_section_prism")
A = float(np.sqrt(0.6))
WEIGHTS = (5 / 9, 8 / 9, 5 / 9)
SIDES = ("suction", "pressure")


def _load(path: str, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


S = _load(os.path.join(FOLDER, "sections.py"), "blade_section_stress_sections")


@functools.lru_cache(maxsize=None)
def _section(cap_scale: float = 1.0, element_size: float = S.STRESS_MESH["element_size"]):
    geometry, mesh = S.build("spar", cap_scale, element_size, S.STRESS_MESH["rows_per_ply"])
    return geometry, mesh, SolidSectionAnalysis(mesh)


@pytest.fixture(scope="module")
def reference() -> dict:
    with open(os.path.join(FOLDER, "reference_spar_stress.json"), encoding="utf-8") as f:
        ref = json.load(f)
    np.testing.assert_allclose(ref["section_forces"], S.STRESS_FORCES)
    return ref


def _mean_cap_stress(mesh, side: str, stress) -> float:
    """Area mean of ``stress(element, i, j)`` over the 3 x 3 Gauss points of one cap."""
    total = area = 0.0
    for e, label in enumerate(mesh.labels):
        if label.startswith(f"spar_cap_{side}"):
            for i in range(3):
                for j in range(3):
                    J = shape(mesh.kinds[e], (i - 1) * A, (j - 1) * A)[1] @ mesh.nodes[mesh.elements[e]]
                    dA = WEIGHTS[i] * WEIGHTS[j] * np.linalg.det(J)
                    total, area = total + dA * stress(e, i, j), area + dA
    return total / area


def _solid_cap_stress(mesh, analysis, side: str) -> float:
    return _mean_cap_stress(mesh, side, lambda e, i, j: analysis.stress_at(
        e, (i - 1) * A, (j - 1) * A, forces=S.STRESS_FORCES).stress[0])


def _thin_walled_cap_stress(geometry, side: str) -> float:
    """Length mean of the carbon ply's axial stress over the walls of one cap."""
    analysis = geometry.analysis()
    recovery, section = SaintVenantRecovery(analysis), analysis.section
    total = length = 0.0
    for wall in section.walls:
        if geometry.wall_names[wall.wall_id].startswith(f"spar_cap_{side}"):
            a, b = (np.asarray(p, float) for p in section.endpoints(wall))
            L = float(np.linalg.norm(b - a))
            plies = analysis.laminates[wall.laminate_id].plies
            at = recovery.at(wall.wall_id, 0.5 * L, S.STRESS_FORCES, points_per_ply=3)
            carbon = [p.stress_wall[0] for p in at.plies if plies[p.ply].material.elastic.E1 == S.CARBON["E1"]]
            total, length = total + L * float(np.mean(carbon)), length + L
    return total / length


@pytest.mark.parametrize("side", SIDES)
def test_cap_stress_matches_the_prism(reference, side):
    """Code to code. The meshes are the same in section, so what is left comes from the prism's bricks and
    ends; 0.05 % is five times the difference found."""
    _, mesh, analysis = _section()
    point = {tuple(ip): k for k, ip in enumerate(reference["ip_xi_eta"])}
    prism = _mean_cap_stress(mesh, side, lambda e, i, j: reference["gauss_stress"][e][point[(i - 1, j - 1)]][0])
    assert _solid_cap_stress(mesh, analysis, side) == pytest.approx(prism, rel=5e-4)


@pytest.mark.parametrize("side", SIDES)
def test_cap_stress_matches_the_thin_walled_section(side):
    """Numerics. The 2D caps hold less carbon (they end on the webs' faces), so their stress is higher
    by that ratio. With the carbon stiffness scaled to match, the caps carry the same force: the scaled
    stress over the ratio is the thin-walled one. 0.3 % is the bound that EA and EI hold to
    (``test_blade_section_models.py``)."""
    geometry, mesh, analysis = _section()
    ratio = S.carbon_area_thin_walled(geometry) / S.carbon_area_2d(mesh)
    thin = _thin_walled_cap_stress(geometry, side)
    assert _solid_cap_stress(mesh, analysis, side) / thin == pytest.approx(ratio, rel=3e-3)
    _, scaled_mesh, scaled = _section(ratio)
    assert _solid_cap_stress(scaled_mesh, scaled, side) / ratio == pytest.approx(thin, rel=3e-3)


def _cap_ends(mesh, side: str):
    y = np.concatenate([mesh.nodes[c][:, 0] for c, label in zip(mesh.elements, mesh.labels)
                        if label.startswith(f"spar_cap_{side}")])
    return y.min(), y.max()


def test_interlaminar_shear_away_from_the_corners_matches_the_prism(reference):
    """Code to code, at the same points of both models: the cap-to-skin interfaces.

    3 % of the largest shear is twice the difference found. What is left comes from the prism: it
    falls with the length of the prism's bricks (README, "Stresses")."""
    _, mesh, analysis = _section()
    check = _load(os.path.join(ROOT, "examples", "blade", "11_blade_section_2d", "prism_check.py"), "prism_check")
    rows = []
    for r in check.compare(analysis, mesh, S.STRESS_FORCES, reference)["rows"]:
        cap = [mesh.labels[r[k]] for k in ("below", "above") if mesh.labels[r[k]].startswith("spar_cap")]
        if len(cap) == 1:
            low, high = _cap_ends(mesh, cap[0].split("_")[2])
            if low + 2 * S.CAP_T < r["y"] < high - 2 * S.CAP_T:
                rows.append(r)
    assert len(rows) > 60
    solid, prism = (np.array([r[k] for r in rows]) for k in ("2d", "prism"))
    scale = np.hypot(prism[:, 1], prism[:, 2]).max()
    assert np.abs(solid - prism).max() / scale < 0.03


def test_interlaminar_shear_away_from_the_corners_does_not_move_with_the_mesh():
    """Numerics: the mean axial shear on a cap-to-skin interface, away from the cap's ends, on elements
    of 20 and 10 mm. 1.5 % is twice the change found; the peak at the corner grows by a quarter."""
    means = []
    for size in (0.02, 0.01):
        _, mesh, analysis = _section(1.0, size)
        low, high = _cap_ends(mesh, "suction")
        points = []
        for below, above in analysis.ply_interfaces():
            if sum(mesh.labels[e].startswith("spar_cap_suction") for e in (below, above)) == 1:
                for xi in (-A, 0.0, A):
                    y, _, stress = analysis.interface_stress(below, above, xi, forces=S.STRESS_FORCES)
                    if low + 2 * S.CAP_T <= y <= high - 2 * S.CAP_T:
                        points.append((y, stress[2]))
        y, tau = np.array(sorted(points)).T
        means.append(float(np.sum(0.5 * (tau[1:] + tau[:-1]) * np.diff(y)) / (y[-1] - y[0])))
    assert means[0] == pytest.approx(means[1], rel=0.015)
