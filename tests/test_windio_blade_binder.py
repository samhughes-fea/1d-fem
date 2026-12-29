"""The windIO blade binder of examples 29 and 30 takes every ply from the blade file (EX-006).

Check type: numerics (code behaviour), on a made-up windIO blade: two materials and the
three layers of one sandwich web, no published design. The binder must stack a web from
the file's skin, filler and skin layers, and must refuse a wall segment that no layer
reaches rather than give it a stand-in ply at the kernel's wall thickness (bug EX-006 in
docs/d/D10_bug_log.md: it gave such a web one ply of its skin glass at the whole sandwich
thickness, several times too stiff in plane).
"""

import os
import sys

import pytest

pytest.importorskip("plybook")
from plybook.windio import book_from_windio  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "examples", "_shared"))
import windio_blade  # noqa: E402

#: A made-up blade's materials, in windIO form: a biaxial glass and a foam core.
MATERIALS = [
    {"name": "glass_biax", "orth": 1, "E": [11.0e9, 11.0e9, 9.0e9], "G": [13.0e9, 3.5e9, 3.5e9],
     "nu": [0.5, 0.25, 0.25], "rho": 1850.0},
    {"name": "foam", "orth": 0, "E": 1.3e8, "nu": 0.3, "rho": 130.0},
]
#: Its one shear web, a sandwich: skin, core, skin (each layer's geometry is the kernel's).
LAYERS = [{"name": "web0_skinLE", "material": "glass_biax"},
          {"name": "web0_filler", "material": "foam"},
          {"name": "web0_skinTE", "material": "glass_biax"},
          {"name": "Shell_skin", "material": "glass_biax"}]
SKIN, CORE = 1.0e-3, 28.0e-3


@pytest.fixture(scope="module")
def laminate_for():
    return windio_blade.binder(book_from_windio(MATERIALS, LAYERS))


def test_a_web_takes_its_layers_from_the_blade_file(laminate_for):
    lam = laminate_for(("web0_skinTE", "web0_filler", "web0_skinLE"), (SKIN, CORE, SKIN), 20.0)
    assert lam.thickness == pytest.approx(2 * SKIN + CORE, rel=1e-12)
    assert [p.material.name for p in lam.plies] == ["glass_biax", "foam", "glass_biax"]


@pytest.mark.parametrize("keys", [("shear_web_0",), ("skin_suction_surface:between_webs",),
                                  ("spar_cap_suction", "skin_suction_surface:spar_cap")])
def test_a_wall_no_layer_reaches_is_an_error_not_a_stand_in(laminate_for, keys):
    # the kernel's wall label at its wall thickness, as segment_laminates passes it; the
    # old binder answered a web with one 30 mm ply of web0_skinLE and a skin with Shell_skin
    with pytest.raises(ValueError, match=r"no windIO layer reaches the wall segment .* at z = 111\.5 m"):
        laminate_for(keys, (2 * SKIN + CORE,) * len(keys), 111.5)


def test_a_key_that_is_neither_a_layer_nor_a_wall_is_still_an_error(laminate_for):
    with pytest.raises(KeyError, match="not in the ply book"):
        laminate_for(("web0_skinLE", "glue"), (SKIN, SKIN), 20.0)
