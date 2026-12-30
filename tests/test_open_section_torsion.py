"""Bug SC-003: thin-walled GBT on open sections whose walls couple extension with shear is too
stiff in torsion near a clamp unless it takes all the section's shear-lag modes. The pinned
section model says nothing, so 1d-fem warns (D10 SC-003)."""

from __future__ import annotations

import os
import sys
import warnings

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "examples", "_shared"))

import thin_walled_jobs as common  # noqa: E402

from onedfem.pre_processing.open_section_torsion import section_model_warns, warn_open_section_torsion  # noqa: E402
from onedfem.pre_processing.section_job import _restrained  # noqa: E402

pytestmark = pytest.mark.skipif(section_model_warns(), reason="SC-003: the section model warns itself")

CFJ = common.Material(135e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1550.0)
ALU = common.Material(70e9, 70e9, 26.9e9, 0.3, 26.9e9, 26.9e9, 2700.0)


def _section(kind, cap, web=(0.0,) * 4, material=CFJ, closed=False):
    """A 0.3 x 0.3 m channel, I-section or box with 0.5 mm plies: laminate 1 on the caps, 2 on the webs."""
    B = H = 0.3
    if kind == "channel":
        pts = {1: (B / 2, -H / 2), 2: (-B / 2, -H / 2), 3: (-B / 2, H / 2), 4: (B / 2, H / 2)}
        walls = [(1, 1, 2, 1), (2, 2, 3, 2), (3, 3, 4, 1)] + ([(4, 4, 1, 2)] if closed else [])
    else:
        pts = {1: (-B / 2, -H / 2), 2: (0.0, -H / 2), 3: (B / 2, -H / 2),
               4: (-B / 2, H / 2), 5: (0.0, H / 2), 6: (B / 2, H / 2)}
        walls = [(1, 1, 2, 1), (2, 2, 3, 1), (3, 4, 5, 1), (4, 5, 6, 1), (5, 2, 5, 2)]
    spec = common.SectionSpec(pts, walls, {1: material},
                              {1: [(1, a, 0.5e-3) for a in cap], 2: [(1, a, 0.5e-3) for a in web]}, n_sub=4)
    return _restrained(common.build_analysis(spec))


@pytest.mark.parametrize("kind, cap, walls", [("channel", (30.0,) * 4, "1, 3"),
                                              ("I", (30.0,) * 4, "1, 2, 3, 4"),
                                              ("channel", (15.0,) * 4, "1, 3")])
def test_open_section_with_coupled_caps_and_no_shear_modes_warns(kind, cap, walls):
    """[30] caps: 0.72 (channel) and 0.54 (I-section) of the twist with all shear modes, clamped at one end."""
    with pytest.warns(UserWarning, match=rf"^section 7: walls {walls} of this open section .*takes 0 of .*SC-003"):
        warn_open_section_torsion(_section(kind, cap), 7, 0)


@pytest.mark.parametrize("kind, cap, web", [("channel", (0.0,) * 4, (0.0,) * 4),
                                            ("channel", (30.0, -30.0, -30.0, 30.0), (0.0,) * 4),
                                            ("I", (45.0, -45.0, -45.0, 45.0), (45.0, -45.0, -45.0, 45.0)),
                                            ("channel", (60.0,) * 4, (0.0,) * 4)])
def test_open_section_with_balanced_or_steep_walls_stays_silent(kind, cap, web):
    """Within 2 % of the twist with all shear modes: [0] 0.96 (ordinary shear lag), ±30 0.98, ±45 1.00, [60] 0.99."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warn_open_section_torsion(_section(kind, cap, web), 7, 0)


def test_all_shear_modes_closed_and_isotropic_sections_stay_silent():
    from anisotropic_section_model.thin_walled import CrossSectionModes

    coupled = _section("channel", (30.0,) * 4)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        warn_open_section_torsion(coupled, 7, CrossSectionModes(coupled).n_shear_modes)
        warn_open_section_torsion(_section("channel", (30.0,) * 4, closed=True), 7, 0)
        warn_open_section_torsion(_section("channel", (0.0,) * 4, material=ALU), 7, 0)


def test_some_shear_modes_still_warn():
    with pytest.warns(UserWarning, match=r"takes 2 of its \d+ shear-lag modes"):
        warn_open_section_torsion(_section("channel", (30.0,) * 4), 7, 2)
