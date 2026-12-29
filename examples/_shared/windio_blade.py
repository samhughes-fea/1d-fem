"""A windIO blade through the suite chain, for the blade examples (29, 30).

implicit-geometry-kernel lofts the blade and places every windIO layer on it as a layer
extent; plybook turns the windIO materials and layers into a ply book; ``binder`` gives
``blade_beam_job`` the ``laminate_for`` that binds each wall segment's layers to plies.
"""

from __future__ import annotations

from typing import Callable, Dict, Tuple


def blade(windio):
    """``(doc, geometry, extents, book)`` of the windIO file ``windio``.

    The blade is lofted with a pinched trailing edge (``trailing_edge="pinch"``), named
    here because the geometry kernel's default has been ``"medial"`` since 0.9.15. A
    layered job (``layers_for``, ``laminate_for``) on a medial edge leaves out the
    trailing-edge bond and the pressed skins (JI-002, issue #362); on a pinched
    edge it gives the same section as a job by wall label (bug EX-007).
    """
    from implicit_geometry_kernel.blade import (
        blade_from_windio,
        layer_extents_from_windio,
        read_windio_document,
    )
    from plybook.windio import book_from_windio

    doc = read_windio_document(str(windio))
    geo = blade_from_windio(doc, trailing_edge="pinch")
    extents, skipped = layer_extents_from_windio(doc, geo)
    if skipped:
        raise RuntimeError(f"the kernel placed no extent for windIO layers {skipped}")
    book = book_from_windio(doc["materials"], doc["components"]["blade"]["structure"]["layers"])
    return doc, geo, extents, book


def layers_for(geo, extents) -> Callable:
    """``layers_for(cut)`` for ``blade_beam_job``: each cut's layers from the kernel's section jet.

    The jet at the cut's arc length (``blade.probe``) carries the same builder cut, so its
    ``layer_assignment(extents)`` binds to the cut's own mid-surface segments. The field is
    built on the blade's own stations (``refine=False``): only its cuts are read here.
    """
    from implicit_geometry_kernel.blade import BladeField, probe, reference_axis

    field, axis = BladeField(geo, refine=False), reference_axis(geo)

    def layers(cut):
        return probe(field, float(axis.arc_length([float(cut.z)])[0])).layer_assignment(extents)

    return layers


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
