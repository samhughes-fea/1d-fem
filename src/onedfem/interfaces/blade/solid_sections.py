# interfaces/blade/solid_sections.py
"""2D section meshes of an implicit-geometry-kernel blade section.

``section_mesh(cut, laminates, mesher)`` has the geometry kernel mesh a ``SectionCut``'s
material and the section provider bind the laminates to it; ``write_section_mesh_2d``
writes ``section_mesh_2d.txt``. This package builds no section geometry of its own and
does not import the kernel: ``mesher`` is the kernel's
``implicit_geometry_kernel.mesh.section_solid_mesh``, passed in.

``section_mesh_from_cut``, the section provider's own mesher, is deprecated; until the
kernel's meshes every blade section it is the way round one that the kernel's refuses.
"""

from __future__ import annotations

import warnings
from typing import Any, Callable, Mapping, Optional

import numpy as np

from onedfem.sections import section_import

__all__ = ["section_mesh", "section_mesh_from_cut", "write_section_mesh_2d"]


def section_mesh(
    cut: Any,
    laminates: Any,
    mesher: Callable[..., Any],
    library: Optional[Mapping[int, object]] = None,
    *,
    element_size: Optional[float] = None,
    rows_per_ply: int = 1,
    thickness_tol: float = 0.01,
    materials: Optional[Mapping[object, object]] = None,
    section_id: Optional[int] = None,
) -> Any:
    """The geometry kernel's layered mesh of ``cut``'s walls, bound to laminates.

    Every ply is a sub-layer with its interfaces on mesh lines, and the cells stay hollow.
    A ply that thickens keeps the outer mould line of a skin or cap, and the mid-line of a
    web, in the mesh's thickness velocities.

    Parameters
    ----------
    cut : SectionCut
        The kernel's cut (``BladeGeometry.section_at(z)``).
    laminates, library
        Laminate binding, as for ``thin_walled_from_cut``. Each laminate's thickness must be
        its wall's within ``thickness_tol``: the mesh takes the wall's thickness from the
        geometry and splits it in the plies' proportions.
    mesher : callable
        ``implicit_geometry_kernel.mesh.section_solid_mesh`` (kernel 0.9.18 or later).
    element_size : float, optional
        Element length along the walls (the kernel's default is 1 % of the chord).
    rows_per_ply : int
        Element rows through each ply.
    thickness_tol : float
        Allowed relative difference between a laminate and its wall.
    materials : mapping, optional
        3D materials for ply materials.
    section_id : int, optional

    Returns
    -------
    SectionMesh
        The section provider's mesh, measured from the cut's pitch-axis point.
    """
    kernel_layer_split = section_import("solid.from_kernel", "kernel_layer_split")
    SectionMesh = section_import("solid.mesh", "SectionMesh")
    split = kernel_layer_split(cut, laminates, library, thickness_tol=thickness_tol)
    mesh = mesher(cut, element_size=element_size, rows_per_layer=rows_per_ply, order=2, regions="walls", split=split)
    return SectionMesh.from_kernel(mesh, laminates, section_id=section_id, library=library, materials=materials,
                                   origin=np.asarray(cut.offset, dtype=np.float64))


def write_section_mesh_2d(*args: Any, **kwargs: Any) -> Any:
    """Write ``section_mesh_2d.txt``: the section provider's ``solid.from_geometry.write_section_mesh_2d``."""
    return section_import("solid.from_geometry", "write_section_mesh_2d")(*args, **kwargs)


def section_mesh_from_cut(*args: Any, **kwargs: Any) -> Any:
    """The section provider's own mesh of a cut. Deprecated: use :func:`section_mesh`."""
    warnings.warn("onedfem.interfaces.blade.solid_sections.section_mesh_from_cut is deprecated and will be removed "
                  "once the kernel's mesher takes every blade section, not before 0.10.0: use section_mesh(cut, laminates, implicit_geometry_kernel.mesh.section_solid_mesh)",
                  DeprecationWarning, stacklevel=2)
    return section_import("solid.from_geometry", "section_mesh_from_cut")(*args, **kwargs)
