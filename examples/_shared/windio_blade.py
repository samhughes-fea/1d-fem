"""A windIO blade through the suite chain, for the blade examples (29, 30).

implicit-geometry-kernel lofts the blade and places every windIO layer on it as a layer
extent; plybook turns the windIO materials and layers into a ply book; ``binder`` gives
``blade_beam_job`` the ``laminate_for`` that binds each wall segment's layers to plies.
"""

from __future__ import annotations

from typing import Callable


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


def binder(book) -> Callable:
    """``laminate_for(keys, thicknesses, z)`` for ``blade_beam_job``.

    Every segment's plies are the windIO layers the kernel places on it (``layers_for``),
    each at the file's own thickness: a web takes its skin, filler and skin layers from the
    file. A segment that no windIO layer reaches arrives with its wall labels
    (``shear_web_0``, ``skin_suction_surface:...``) and the kernel's wall thicknesses. The
    file gives no plies for it, so this is an error that names the segment and its span,
    never a guessed laminate (bug EX-006 in the D10 bug log: such a segment used to take
    one ply of the web's skin or the outer skin at the whole wall thickness). Any other key
    the book lacks is an error too.
    """

    def laminate_for(keys, thicknesses, z):
        missing = [k for k in keys if k not in book]
        walls = [k for k in missing if k.startswith(_WALL_LABELS)]
        if walls:
            raise ValueError(
                f"no windIO layer reaches the wall segment {', '.join(map(repr, walls))} at z = {z:g} m: "
                "the blade file gives no plies for it, so no laminate is guessed; check the layer "
                "extents' span and arc ranges there")
        if missing:
            raise KeyError(f"segment layer {missing[0]!r} at z = {z:g} m is not in the ply book")
        return book.laminate(list(keys), thicknesses, z)

    return laminate_for


#: The geometry kernel's wall labels, which a segment keeps when no layer reaches it.
_WALL_LABELS = ("shear_web_", "skin_", "spar_cap_")
