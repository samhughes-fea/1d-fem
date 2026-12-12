# interfaces/blade/blade_beam_job.py
"""A 1d-fem beam job for a blade or wing lofted by implicit-geometry-kernel.

``blade_beam_job(job_dir, geometry, laminates, n_elements)`` writes the whole job for a
``BladeGeometry``: the reference axis, the elements and their twist rate, one section
per element cut at its mid-span, the root clamp and any nodal loads.

Axes
----
The suite exchanges vectors in the geometry kernel's blade frame B (implicit-geometry-kernel
R1): ``X_B`` flapwise towards the suction side, ``Y_B`` edgewise towards the trailing
edge, ``Z_B`` root to tip, right-handed. ``b_to_job`` and ``job_to_b`` convert loads and
results between B and the job's axes; use them at this interface.

The geometry's cuts and meshes are in the kernel's Cartesian order, ``z`` along the
span, ``x`` along the chord (towards the trailing edge) and ``y`` through the thickness
(suction side positive): B with its first two axes swapped, a reflection of it (kernel
R1.27 to R1.29). The job's global axes are a cyclic relabelling of that order, which keeps
them right handed::

    X = z (span),   Y = x (chord),   Z = y (flap)

so a straight blade lies along global ``X`` and its elements' own axes (``x`` along
the beam, ``y`` = ``Z cross x``, ``z`` up; ``element_frame.straight_frame``) are the
section axes ``(y_s, z_s) = (x, y)`` the section builders use. ``blade_to_job`` and
``job_to_blade`` map vectors in that Cartesian order. From B the job axes are a
reflection, so moments and rotations (pseudo-vectors) change sign on the way::

    job (X, Y, Z) = (Z_B, Y_B, X_B),   job (M_X, M_Y, M_Z) = -(M_Z, M_Y, M_X)_B

Reference axis
--------------
Nodes sit on the pitch axis: node ``i`` at ``(z_i, offset_x(z_i), offset_y(z_i))``,
the station offsets (presweep edgewise, prebend flapwise) interpolated as the geometry
interpolates them. A prebent or swept blade is a chain of straight elements along that
polyline, so only the pretwist rate ``k_x0`` goes into ``precurvature.txt``; its bending
curvatures ``k_y0`` (prebend) and ``k_z0`` (presweep) stay zero. The
sections are measured from the pitch-axis point of their cut, so they ride on the
axis.

Sections and twist
------------------
Each element takes the section cut at its mid-span, ``geometry.section_at(z_mid)``,
as the geometry builds it: already twisted, so a layout's flapwise webs (``"-F"``)
stay normal to the rotor plane. That is why the ``[twist]`` column of ``element.txt``
is not used: a twisted ``-F`` cut is not a turned copy of the untwisted one. The twist
gradient becomes the element's pretwist rate, ``k_x0`` in ``precurvature.txt``. The
geometry's twist is nose up, a turn of the section by ``-t`` about the span, so

    k_x0 = -(t(z_1) - t(z_0)) / L          (radians per metre)

over an element of length ``L`` between nodes at ``z_0`` and ``z_1``. A pretwisted
element is the twisting arc of ``framed_element``: its section turns at ``k_x0`` along
it, matching the cut at its middle, and the helical fibres add their extension-twist
coupling (``SectionAnalysis.with_pretwist``).

Taper
-----
Each element is a prismatic beam of its mid-span section plus the taper (Resal) coupling of
``thin_walled.taper``: the caps and skins of a tapered blade are inclined to its axis, so they
carry part of the shear and the beam is stiffer in shear than a prismatic one. It is written to
``section_taper.txt`` (``taper=False`` leaves it out). On the outboard 20 m of the IEA 15 MW
blade it takes the flapwise tip deflection from 5.5 % above a shell model to within 0.5 %.

Cuts lie in planes of constant ``z``, not normal to a prebent or swept axis; the
difference is second order in the axis slope.

``kind="thin_walled"`` writes ``laminate.txt`` and ``section_geometry.txt``
(``thin_walled_from_cut``); ``kind="2d"`` writes ``section_mesh_2d.txt``
(``section_mesh_from_cut``, a conforming layered mesh), with ``laminate.txt`` (the laminates
of its ply tags) where every cut numbers them alike, as a ``library`` makes them. A 2D
section's taper also carries its rates per ply of the mesh (``[Section_Taper_Ply_Rate]``),
so tapered 2D blades take layup sensitivities. Both write
``element_section.txt``, section ``e + 1`` for element ``e``.

Loads are nodal point loads (``loads``) and line loads per length of the axis
(``line_loads``, written to ``distributed_load.txt`` against span position). The
classical ``material.txt`` and ``section.txt`` rows the parsers need are placeholders:
the sections replace them.
"""

from __future__ import annotations

import os
import shutil
from dataclasses import dataclass, field
from typing import Callable, Dict, Mapping, Optional, Sequence

import numpy as np
from onedfem.pre_processing.parsing.region_laminate_parser import region_laminates
from onedfem.sections import section_import

__all__ = ["BladeBeamJob", "blade_beam_job", "b_to_job", "job_to_b", "blade_to_job", "job_to_blade",
           "NONLINEAR_SETTINGS"]

STANDARD_DOFS = ("UX", "UY", "UZ", "RX", "RY", "RZ")


def framed_types():
    """Element types that take a blade's rotated and pretwisted elements (``supports_element_frame``)."""
    from onedfem.pre_processing.element_library.element_factory import ElementFactory

    return ElementFactory.types_with("supports_element_frame")


_SETTINGS = "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\nmax_iterations = 500\n"
#: default settings of a corotational blade: nonlinear static, the load in ten increments
NONLINEAR_SETTINGS = ("[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-6\n"
                      "relative_tolerance = 1e-8\nrelative_reference = first_residual\nmax_iterations = 40\n"
                      "tolerance_delta_u = 1e-12\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
                      "[Nonlinear]\nnum_increments = 10\nline_search = false\n")


def b_to_job(v: Sequence[float]) -> np.ndarray:
    """Components in the kernel's blade frame B ``(X_B, Y_B, Z_B)`` (or a force-moment, or
    displacement-rotation, 6-vector) in job axes ``(X, Y, Z)``. Moments and rotations
    change sign: the job axes are a reflection of B."""
    v = np.asarray(v, dtype=np.float64)
    if v.shape == (3,):
        return v[[2, 1, 0]]
    if v.shape == (6,):
        return np.concatenate([v[[2, 1, 0]], -v[[5, 4, 3]]])
    raise ValueError("expected 3 or 6 components")


def job_to_b(v: Sequence[float]) -> np.ndarray:
    """Job-axis ``(X, Y, Z)`` components (or a 6-vector) in the kernel's blade frame B; the
    inverse of ``b_to_job`` (the same map)."""
    return b_to_job(v)


def blade_to_job(v: Sequence[float]) -> np.ndarray:
    """Kernel Cartesian ``(x, y, z)`` components (or a force-moment 6-vector) in job axes
    ``(X, Y, Z)``. For loads in the suite's frame B use ``b_to_job``."""
    v = np.asarray(v, dtype=np.float64)
    if v.shape == (3,):
        return v[[2, 0, 1]]
    if v.shape == (6,):
        return np.concatenate([v[[2, 0, 1]], v[[5, 3, 4]]])
    raise ValueError("expected 3 or 6 components")


def job_to_blade(v: Sequence[float]) -> np.ndarray:
    """Job-axis ``(X, Y, Z)`` components (or a 6-vector) in the kernel's Cartesian order
    ``(x, y, z)``. For results in the suite's frame B use ``job_to_b``."""
    v = np.asarray(v, dtype=np.float64)
    if v.shape == (3,):
        return v[[1, 2, 0]]
    if v.shape == (6,):
        return np.concatenate([v[[1, 2, 0]], v[[4, 5, 3]]])
    raise ValueError("expected 3 or 6 components")


@dataclass
class BladeBeamJob:
    """What ``blade_beam_job`` wrote.

    Attributes
    ----------
    job_dir : str
    kind : str
        ``"thin_walled"`` or ``"2d"``.
    z : ndarray (n + 1,)
        Span position of each node.
    nodes : ndarray (n + 1, 3)
        Node coordinates in job axes.
    z_cut : ndarray (n,)
        Span position of each element's section cut.
    twist : ndarray (n + 1,)
        Geometry twist at each node, degrees (nose up).
    pretwist : ndarray (n,)
        ``k_x0`` of each element, rad/m.
    sections : dict
        Section id to its ``GeometrySection`` (thin-walled) or ``SectionMesh`` (2D).
    element_type : str
    tapers : dict
        Element id to its ``SectionTaper`` (empty with ``taper=False``).
    """

    job_dir: str
    kind: str
    z: np.ndarray
    nodes: np.ndarray
    z_cut: np.ndarray
    twist: np.ndarray
    pretwist: np.ndarray
    sections: Dict[int, object]
    element_type: str
    loads: Dict[int, np.ndarray] = field(default_factory=dict)
    tapers: Dict[int, object] = field(default_factory=dict)

    @property
    def n_elements(self) -> int:
        return int(self.z_cut.size)

    def node_at(self, z: float) -> int:
        """Index of the node at span position ``z``."""
        i = int(np.argmin(np.abs(self.z - z)))
        if abs(self.z[i] - z) > 1e-9 * max(1.0, float(np.ptp(self.z))):
            raise ValueError(f"no node at z = {z}; nodes are at {self.z.tolist()}")
        return i


def _span_nodes(geometry, n_elements: Optional[int], z_nodes: Optional[Sequence[float]],
                breaks: Sequence[float] = ()) -> np.ndarray:
    z0, z1 = geometry.stations[0].z, geometry.stations[-1].z
    if z_nodes is not None:
        z = np.asarray(z_nodes, dtype=np.float64)
        if z.ndim != 1 or z.size < 2 or np.any(np.diff(z) <= 0.0):
            raise ValueError("z_nodes must be at least two increasing span positions")
        if z[0] < z0 - 1e-9 or z[-1] > z1 + 1e-9:
            raise ValueError(f"z_nodes must lie between the first and last stations ({z0} to {z1})")
    else:
        if n_elements is None or int(n_elements) < 1:
            raise ValueError("give n_elements (>= 1) or z_nodes")
        z = np.linspace(z0, z1, int(n_elements) + 1)
    return _with_breaks(z, breaks)


def _with_breaks(z: np.ndarray, breaks: Sequence[float]) -> np.ndarray:
    """``z`` with a node at every break inside it.

    A break within a tenth of the element it falls in of an interior node moves that
    node onto it (no sliver elements); any other break is a new node. The end nodes
    never move, and breaks outside ``(z[0], z[-1])`` are ignored.
    """
    b = np.asarray(breaks, dtype=np.float64).ravel()
    if b.size and not np.all(np.isfinite(b)):
        raise ValueError("breaks must be finite span positions")
    z = np.array(z, dtype=np.float64, copy=True)
    tol = 1e-9 * max(1.0, float(np.ptp(z)))
    fixed = np.zeros(z.size, dtype=bool)
    fixed[[0, -1]] = True
    for zb in np.unique(b):
        if not z[0] + tol < zb < z[-1] - tol:
            continue
        k = int(np.searchsorted(z, zb))  # z[k-1] < zb <= z[k]
        length = z[k] - z[k - 1]
        near = min((k - 1, k), key=lambda j: abs(z[j] - zb))
        if abs(z[near] - zb) <= tol:
            fixed[near] = True
        elif not fixed[near] and abs(z[near] - zb) <= 0.1 * length:
            z[near] = zb
            fixed[near] = True
        else:
            z = np.insert(z, k, zb)
            fixed = np.insert(fixed, k, True)
    return z


def _layered_from_cut(cut, layers_for, laminate_for, thickness_tol, section_id):
    """The cut's ``GeometrySection`` with one laminate per mid-surface segment (``laminate_for``).

    The layer keys and thicknesses come from ``layers_for(cut)`` (the geometry kernel's
    ``cut_layer_assignment``) and the stacks, placed on the outer mould line, from the
    section model (``segment_laminates``); this only numbers them as
    ``thin_walled_from_cut`` numbers its walls, from the pitch-axis point.
    """
    segment_laminates, GeometrySection = section_import("thin_walled.from_geometry", "segment_laminates",
                                                        "GeometrySection")
    MidlineGeometry, MidlineWall = section_import("thin_walled.thin_walled_geometry", "MidlineGeometry", "MidlineWall")
    WallLaminate = section_import("thin_walled.laminate", "WallLaminate")
    mid = cut.mid_surface()
    stacks = segment_laminates(cut, layers_for(cut), laminate_for, thickness_tol)
    o = np.asarray(cut.offset, float)
    ids: Dict[int, int] = {}
    lams: Dict[int, object] = {}
    stack_names: Dict[int, str] = {}
    walls, names, layers, used = [], {}, {}, set()
    for k, (seg, (keys, lam)) in enumerate(zip(mid.segments, stacks), start=1):
        if id(lam) not in ids:
            lid = len(ids) + 1
            ids[id(lam)] = lid
            lams[lid] = WallLaminate(list(lam.plies), offset=float(lam.offset))
            stack_names[lid] = "+".join(keys)
        walls.append(MidlineWall(k, seg.start + 1, seg.end + 1, ids[id(lam)]))
        names[k] = seg.name
        layers[k] = tuple(keys)
        used.update((seg.start + 1, seg.end + 1))
    points = {k + 1: tuple(p - o) for k, p in enumerate(np.asarray(mid.points, float)) if k + 1 in used}
    section = MidlineGeometry(points, walls, lams.keys(), section_id=section_id)
    return GeometrySection(section, lams, names, layers, stack_names, (float(o[0]), float(o[1])), float(cut.z))


def _laminate_key(lam):
    return (tuple((p.material, float(p.angle), float(p.thickness)) for p in lam.lcm_plies), float(lam.shear_correction),
            float(getattr(lam, "offset", 0.0)))


def blade_beam_job(
    job_dir: str,
    geometry,
    laminates: Mapping[str, object],
    n_elements: Optional[int] = None,
    kind: str = "thin_walled",
    *,
    z_nodes: Optional[Sequence[float]] = None,
    library: Optional[Mapping[int, object]] = None,
    element_type: str = "LinearTimoshenkoBeamElement3D",
    pretwist: bool = True,
    taper: bool = True,
    n_sub: int = 1,
    mesh_options: Optional[Mapping[str, object]] = None,
    loads: Optional[Mapping[float, Sequence[float]]] = None,
    line_loads: Optional[Mapping[float, Sequence[float]]] = None,
    thickness_tol: float = 0.01,
    settings: Optional[str] = None,
    gbt_modes: int = 0,
    breaks: Sequence[float] = (),
    laminate_for: Optional[Callable[..., object]] = None,
    layers_for: Optional[Callable[[object], object]] = None,
) -> BladeBeamJob:
    """Write a cantilever beam job for ``geometry`` into ``job_dir`` (replaced).

    Parameters
    ----------
    job_dir : str
    geometry : implicit_geometry_kernel.BladeGeometry
    laminates : mapping
        Wall label, region or kind to a ``WallLaminate`` (or a laminate id in
        ``library``). A wall takes its full label, else its region, else its kind
        (``region_laminates``, the rule of ``region_laminate.txt``); the section model
        receives the resolved binding as a callable.
    n_elements : int, optional
        Equal elements from the first station to the last. Or give ``z_nodes``.
    kind : {"thin_walled", "2d"}
    z_nodes : sequence of float, optional
        Span positions of the nodes.
    library : mapping int -> WallLaminate, optional
    element_type : str
        A beam type that takes rotated and curved elements: ``LinearTimoshenkoBeamElement3D``
        (default), ``LinearEulerBernoulliBeamElement3D`` or ``LinearBenscoterBeamElement3D``
        (thin-walled sections; the root warping is held), or their corotational versions
        (``CorotationalTimoshenkoBeamElement3D`` and so on) for large deflection, or
        ``LinearGBTBeamElement3D`` with ``gbt_modes`` cross-section modes (all its extra
        DOFs held at the root; the sections' bases are aligned along the blade when the job
        is read, ``gbt_alignment``).
    pretwist : bool
        Write the twist gradient as each element's pretwist rate (default). Off, each
        element keeps its mid-span section along its length.
    taper : bool
        Write each element's taper (Resal) coupling to ``section_taper.txt`` (default):
        the walls' inclination along the span, from thin-walled cuts just either side of
        the element's mid-point (``section_taper_from_geometry``), for ``kind="2d"`` too.
        Off, each element is a prismatic beam of its mid-span section.
    n_sub : int
        Thin-walled wall subdivision (``[Section_Mesh]``).
    mesh_options : mapping, optional
        Keyword arguments of ``section_mesh_from_cut`` for ``kind="2d"`` (``element_size``,
        ``rows_per_ply``).
    loads : mapping z -> 6 floats, optional
        Nodal loads ``[F_X, F_Y, F_Z, M_X, M_Y, M_Z]`` in job axes at nodes ``z``
        (``b_to_job`` turns loads in the kernel's blade frame B).
    line_loads : mapping z -> 6 floats, optional
        Distributed loads per length of the axis, ``[q_X, q_Y, q_Z, m_X, m_Y, m_Z]`` in job
        axes, sampled at span positions ``z`` (linear between them; the samples must cover
        the blade).
    thickness_tol : float
    settings : str, optional
        ``simulation_settings.txt`` text. Default: linear static with a direct solver, or
        ``NONLINEAR_SETTINGS`` (nonlinear static, ten increments) for corotational types.
    gbt_modes : int
        Distortional modes of each section for ``LinearGBTBeamElement3D`` (the ``[modes]``
        column of ``element_section.txt``).
    breaks : sequence of float
        Span positions every beam element must end at, such as the ply drops of the
        geometry kernel's layer extents (``implicit_geometry_kernel.structure.
        drop_stations(extents, z0, z1)``), so no element straddles a change of
        laminate. Each becomes a node: the nearest interior node moves onto it when
        within a tenth of the element, otherwise a node is added.
    laminate_for : callable, optional
        ``laminate_for(keys, thicknesses, z)``, a ply book's laminate (plybook's
        ``PlyBook.laminate``): each wall segment of every cut then takes the stack of the
        layers the geometry kernel places on it (``layers_for``), through the section model's ``segment_laminates``, instead of one
        laminate per wall label. A segment no extent reaches keeps its wall labels as
        keys, so ``laminate_for`` must also answer those. Thin-walled sections only;
        ``laminates`` may be empty and ``taper`` must be off (the taper coupling reads
        per-wall laminates).
    layers_for : callable, optional
        ``layers_for(cut)``, the layer keys and thicknesses of each mid-surface segment of
        a cut, with ``laminate_for``: the geometry kernel's
        ``lambda cut: cut_layer_assignment(cut, geometry, extents)`` for its layer extents
        (``layer_extents_from_windio``, or built by hand). This package does not import
        the kernel.

    Returns
    -------
    BladeBeamJob
    """
    laminates = region_laminates(laminates)
    if kind not in ("thin_walled", "2d"):
        raise ValueError(f"kind must be 'thin_walled' or '2d', got {kind!r}")
    if (laminate_for is None) != (layers_for is None):
        raise ValueError("laminate_for and layers_for go together: give both or neither")
    if laminate_for is not None:
        if kind != "thin_walled":
            raise ValueError("laminate_for (one laminate per wall segment) needs kind='thin_walled'")
        if taper:
            raise ValueError("taper reads one laminate per wall label; pass taper=False with laminate_for")
    from onedfem.pre_processing.element_library.element_factory import ElementFactory

    types = framed_types()
    if element_type not in types:
        raise ValueError(f"element_type must be one of {', '.join(types)} (types that take a blade's "
                         f"rotated and pretwisted elements); got {element_type!r}")
    gbt = bool(ElementFactory.capability(element_type, "cross_section_modes", False))
    benscoter = bool(ElementFactory.capability(element_type, "restrained_warping", False)) and not gbt
    n_extra = int(ElementFactory.capability(element_type, "extra_dofs", 0) or 0)
    if benscoter and kind != "thin_walled":
        raise ValueError(f"{element_type} (restrained warping) needs thin-walled sections")
    if gbt_modes and not gbt:
        raise ValueError(f"gbt_modes needs an element type with cross-section modes, got {element_type!r}")
    z = _span_nodes(geometry, n_elements, z_nodes, breaks)
    n = z.size - 1
    stations = [geometry.interpolate(float(zi)) for zi in z]
    twist = np.array([s[1] for s in stations])
    nodes = np.array([[zi, s[3][0], s[3][1]] for zi, s in zip(z, stations)], dtype=np.float64)
    L = np.linalg.norm(np.diff(nodes, axis=0), axis=1)
    k_x0 = -np.radians(np.diff(twist)) / L if pretwist else np.zeros(n)
    z_cut = 0.5 * (z[:-1] + z[1:])
    cuts = [geometry.section_at(float(zc)) for zc in z_cut]

    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

    def write(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as fh:
            fh.write(text)

    sections: Dict[int, object] = {}
    if kind == "thin_walled":
        from onedfem.pre_processing.parsing.laminate_parser import format_laminate_file
        from onedfem.pre_processing.parsing.section_geometry_parser import format_section_geometry
        thin_walled_from_cut = section_import("thin_walled.from_geometry", "thin_walled_from_cut")
        MidlineGeometry, MidlineWall = section_import("thin_walled.thin_walled_geometry", "MidlineGeometry", "MidlineWall")

        lam_ids: Dict[object, int] = {}
        lam_by_id: Dict[int, object] = {}
        renumbered: Dict[int, MidlineGeometry] = {}
        for e, cut in enumerate(cuts):
            sid = e + 1
            if laminate_for is not None:
                g = _layered_from_cut(cut, layers_for, laminate_for, thickness_tol, sid)
            else:
                g = thin_walled_from_cut(cut, laminates, library, thickness_tol=thickness_tol, section_id=sid)
            local = {}
            for lid, lam in g.laminates.items():
                key = _laminate_key(lam)
                if key not in lam_ids:
                    lam_ids[key] = len(lam_ids) + 1
                    lam_by_id[lam_ids[key]] = lam
                local[lid] = lam_ids[key]
            sec = g.section
            walls = [MidlineWall(w.wall_id, w.start, w.end, local[w.laminate_id]) for w in sec.walls]
            renumbered[sid] = MidlineGeometry(dict(sec.points), walls, sorted(set(local.values())), section_id=sid)
            sections[sid] = g
        write("laminate.txt", format_laminate_file(lam_by_id))
        write("section_geometry.txt", format_section_geometry(renumbered, {sid: n_sub for sid in renumbered}))
    else:
        section_mesh_from_cut, write_section_mesh_2d = section_import("solid.from_geometry", "section_mesh_from_cut", "write_section_mesh_2d")
        SolidMaterial = section_import("solid.material", "SolidMaterial")

        shared: Dict[object, SolidMaterial] = {}
        for value in list(laminates.values()) + list((library or {}).values()):
            for ply in getattr(value, "plies", ()):
                shared.setdefault(ply.material, SolidMaterial.from_ply(ply.material))
        opts = dict(mesh_options or {})
        for e, cut in enumerate(cuts):
            sections[e + 1] = section_mesh_from_cut(cut, laminates, library, thickness_tol=thickness_tol,
                                                    materials=shared, section_id=e + 1, **opts)
        write_section_mesh_2d(os.path.join(job_dir, "section_mesh_2d.txt"), sections)
        # the laminates of the meshes' ply tags, where every cut numbers them alike: the ply
        # thicknesses reported beside layup sensitivities
        by_id: Dict[int, object] = {}
        if all(by_id.setdefault(int(lid), lam) is lam
               for m in sections.values() for lid, lam in (getattr(m, "laminates", None) or {}).items()) and by_id:
            from onedfem.pre_processing.parsing.laminate_parser import format_laminate_file

            write("laminate.txt", format_laminate_file(by_id))

    write("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
          + "".join(f"{i} {x!r} {y!r} {zz!r}\n" for i, (x, y, zz) in enumerate(nodes.tolist())))
    warp_col, warp = (" [warping]", " 1") if benscoter or gbt else ("", "")
    write("element.txt",
          "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
          f"[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]{warp_col}\n"
          + "".join(f"{e} {e} {e + 1} {element_type} 2 2 2 2 2 2 2{warp}\n" for e in range(n)))
    if np.any(k_x0 != 0.0):
        write("precurvature.txt", "[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n"
              + "".join(f"{e} {float(k)!r} 0.0 0.0\n" for e, k in enumerate(k_x0)))
    write("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n" + "".join(f"{e} 7e10 2.7e10 0.3 0\n" for e in range(n)))
    write("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
          + "".join(f"{e} 1e-3 0.0 1e-8 1e-8 1e-9 0.8333 0.0\n" for e in range(n)))
    modes_col, modes = (" [modes]", f" {int(gbt_modes)}") if gbt else ("", "")
    write("element_section.txt", f"[Element_Section]\n[element_id] [section_id]{modes_col}\n"
          + "".join(f"{e} {e + 1}{modes}\n" for e in range(n)))
    dofs = list(STANDARD_DOFS) + (["Q1"] if benscoter else ["Q*"] if gbt or n_extra else [])
    write("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n"
          + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(dofs)))
    tapers: Dict[int, object] = {}
    if taper:
        from onedfem.pre_processing.parsing.section_taper_parser import format_section_taper_file
        section_taper_from_geometry = section_import("thin_walled.taper", "section_taper_from_geometry")

        for e, zc in enumerate(z_cut):
            # a 2D section's taper also carries its rates in the mesh's ply numbering (contract 3.2)
            plies = {"ply_laminates": sections[e + 1].laminates} if kind == "2d" else {}
            tapers[e] = section_taper_from_geometry(geometry, float(zc), laminates, 1e-3 * float(L[e]), library,
                                                    thickness_tol=thickness_tol, **plies)
        write("section_taper.txt", format_section_taper_file(tapers))
    job = BladeBeamJob(job_dir, kind, z, nodes, z_cut, twist, k_x0, sections, element_type, tapers=tapers)
    rows = []
    for zl, f in (loads or {}).items():
        i = job.node_at(float(zl))
        f = np.asarray(f, dtype=np.float64).reshape(6)
        job.loads[i] = job.loads.get(i, np.zeros(6)) + f
    for i, f in sorted(job.loads.items()):
        rows.append(" ".join(repr(float(v)) for v in nodes[i]) + " " + " ".join(repr(float(v)) for v in f) + "\n")
    if line_loads:
        zs = sorted(float(k) for k in line_loads)
        if zs[0] > z[0] + 1e-9 * max(1.0, float(np.ptp(z))) or zs[-1] < z[-1] - 1e-9 * max(1.0, float(np.ptp(z))):
            raise ValueError(f"line_loads must cover the blade, z = {z[0]} to {z[-1]}; they cover {zs[0]} to {zs[-1]}")
        write("distributed_load.txt", "[Distributed load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
              + "".join(f"{zl!r} 0.0 0.0 " + " ".join(repr(float(v)) for v in np.asarray(line_loads[zl], float).reshape(6))
                        + "\n" for zl in sorted(line_loads, key=float)))
    write("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n" + "".join(rows))
    if settings is None:
        settings = NONLINEAR_SETTINGS if element_type.startswith("Corotational") else _SETTINGS
    write("simulation_settings.txt", settings)
    return job
