"""A windIO blade through the suite chain, for the blade examples (29, 30).

implicit-geometry-kernel lofts the blade and places every windIO layer on it as a layer
extent; plybook turns the windIO materials and layers into a ply book; ``binder`` gives
``blade_beam_job`` the ``laminate_for`` that binds each wall segment's layers to plies.
"""

from __future__ import annotations

from typing import Callable, Dict, Tuple


def blade(windio):
    """``(doc, geometry, extents, book)`` of the windIO file ``windio``."""
    from implicit_geometry_kernel.blade.windio_blade import (blade_from_windio, layer_extents_from_windio,
                                                             read_windio_document)
    from plybook.windio import book_from_windio

    doc = read_windio_document(str(windio))
    geo = blade_from_windio(doc)
    extents, skipped = layer_extents_from_windio(doc, geo)
    if skipped:
        raise RuntimeError(f"the kernel placed no extent for windIO layers {skipped}")
    book = book_from_windio(doc["materials"], doc["components"]["blade"]["structure"]["layers"])
    return doc, geo, extents, book


def binder(book) -> Tuple[Callable, Dict[str, list]]:
    """``laminate_for(keys, thicknesses, z)`` for ``blade_beam_job``, and a log of the stand-ins.

    In three short span ranges of the IEA 15 MW blade the kernel builds walls that no windIO
    layer reaches (implicit-geometry-kernel#281): the shear webs and the skin bays between
    them from 11.65 m to 11.94 m (the web layers start at 11.94 m), the suction-side skin bay
    between the webs from 23.88 m to about 24.7 m, and the webs from 109.84 m (where the web
    layers end) to 114.2 m. Such a segment keeps its wall label and the kernel's wall
    thickness, and takes a stand-in ply at that thickness: a web the web's skin ply
    (``web0_skinLE``), a skin the outer skin ply (``Shell_skin``). Any other key the book
    lacks is an error.
    """
    stand_ins: Dict[str, list] = {}

    def laminate_for(keys, thicknesses, z):
        out = []
        for k in keys:
            if k in book:
                out.append(k)
            elif k.startswith("shear_web_") and k[-1].isdigit():
                out.append(f"web{k[-1]}_skinLE")
                stand_ins.setdefault(k, []).append(round(float(z), 3))
            elif k.startswith("skin_"):
                out.append("Shell_skin")
                stand_ins.setdefault(k, []).append(round(float(z), 3))
            else:
                raise KeyError(f"segment layer {k!r} at z = {z:g} m is not in the ply book")
        return book.laminate(out, thicknesses, z)

    return laminate_for, stand_ins
