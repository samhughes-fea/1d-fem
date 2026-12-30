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
curvatures ``k_y0`` (prebend) and ``k_z0`` (presweep) stay zero (from section jets they
do not: see Section jets). The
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
``section_taper.txt`` (``taper=False`` leaves it out).

With ``laminate_for`` (one laminate per wall segment) the coupling is the section model's
``section_taper`` of two layered cuts either side of the element's middle, with the walls'
axial stiffness ``A`` of the element's own stacks, so the coupling's split by laminate
(``[Section_Taper_Laminate]``) names the laminates of ``laminate.txt``. The coupling is first
order in the walls' slope, and the slope does not say how large its error is: how much the
coupling changes the result does. Run the beam with and without it (``taper=False``) and use a
shell model where the two differ by more than a tenth (R15, taper coupling).

Cuts lie in planes of constant ``z``, not normal to a prebent or swept axis; the
difference is second order in the axis slope.

``kind="thin_walled"`` writes ``laminate.txt`` and ``section_geometry.txt``
(``thin_walled_from_cut``), with the surface each skin and cap keeps when a ply thickens
(``[Laminate_Fixed_Surface]``: its outer face, on the outer mould line); ``kind="2d"`` writes ``section_mesh_2d.txt``
(the geometry kernel's layered solid mesh of each cut, ``section_mesher``), with ``laminate.txt`` (the laminates
of its ply tags) where every cut numbers them alike, as a ``library`` makes them. A 2D
section's taper also carries its rates per ply of the mesh (``[Section_Taper_Ply_Rate]``),
so tapered 2D blades take layup sensitivities. Both write
``element_section.txt``, section ``e + 1`` for element ``e``.

Section jets
------------
With ``probe`` (and ``axis``) the job reads the geometry kernel's blade field instead
(kernel decisions 0041 and 0044): ``probe(s, plane)`` returns the *section jet* at arc
length ``s`` along the reference axis. The span position is then ``s``: ``n_elements``
are equal in arc length, and ``z_nodes`` and ``breaks`` (span positions, the input
format) are converted to ``s`` once, by ``axis.arc_length``. Nodes sit on the axis,
``axis.point(z)``. Each element reads the jet at the middle of its arc:

- its pretwist rate and bending curvatures from the jet's Darboux vector ``kappa`` (per
  metre of arc, in the jet's frame ``d1, d2, d3``), turned into the element's axes::

      k = R_e^T  J  F^T kappa,      (k_x0, k_y0, k_z0) = k

  with ``F`` the jet's frame (rows in the kernel's Cartesian order), ``J`` the map to job
  axes (``blade_to_job``, a rotation) and ``R_e`` the element frame. ``k_x0`` is the
  twist rate the cut path differences from the nodes' twist; ``k_y0`` and ``k_z0``
  (prebend and presweep) make the element an arc, so the chain of elements follows the
  axis's slope as well as its points (``initial_curvature=False`` leaves them zero);
- its thin-walled section from the jet's mid-surface, every vertex on the field. On the
  ``"z"`` plane the section is the constant-``z`` cut, as before; on the ``"normal"``
  plane it lies normal to the axis, its coordinates along the plane's basis ``u1, u2``,
  and the element's ``[twist]`` column turns its axes onto that basis;
- its taper coupling from the jet's span rates (``jet.rates()``, a rate per metre of
  arc): each wall's normal rate ``v_n`` at its points, the velocity that meets every
  wall's normal rate where walls meet, less the rate of the point coordinates are
  measured from. A jet without rates (protocol below 0.3) is differenced with two jets ``1e-3`` of
  the element's arc either side of its middle.

``kind="2d"`` meshes the builder's walls at the jet's span position (``jet.cut``), on
the ``"z"`` plane only, and keeps the taper of two builder cuts. The kernel is read by
duck typing: ``probe`` is ``functools.partial(implicit_geometry_kernel.blade.probe,
BladeField(geometry))`` and ``axis`` is ``implicit_geometry_kernel.blade.reference_axis(
geometry)``, or anything with the same members.

Loads are nodal point loads (``loads``) and line loads per length of the axis
(``line_loads``, written to ``distributed_load.txt`` against span position). The
classical ``material.txt`` and ``section.txt`` rows the parsers need are placeholders:
the sections replace them.
"""

from __future__ import annotations

import functools
import os
import shutil
import warnings
from dataclasses import dataclass, field, replace
from typing import Callable, Dict, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
from onedfem.interfaces.blade.solid_sections import section_mesh
from onedfem.pre_processing import JUNCTIONS, NONLINEAR_SETTINGS, region_laminates, straight_frame
from onedfem.sections import section_import

__all__ = ["BladeBeamJob", "blade_beam_job", "b_to_job", "job_to_b", "blade_to_job", "job_to_blade",
           "NONLINEAR_SETTINGS"]

STANDARD_DOFS = ("UX", "UY", "UZ", "RX", "RY", "RZ")


def framed_types():
    """Element types that take a blade's rotated and pretwisted elements (``supports_element_frame``)."""
    from onedfem.pre_processing import ElementFactory

    return ElementFactory.types_with("supports_element_frame")


_SETTINGS = "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\nmax_iterations = 500\n"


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
    s : ndarray (n + 1,) or None
        Arc length of each node along the reference axis (with ``probe``).
    curvature : ndarray (n, 3) or None
        ``(k_x0, k_y0, k_z0)`` of each element in its own axes (with ``probe``).
    section_twist : ndarray (n,) or None
        The ``[twist]`` column of each element, degrees (with ``probe``).
    jets : list
        The section jet at the middle of each element (with ``probe``).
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
    s: Optional[np.ndarray] = None
    curvature: Optional[np.ndarray] = None
    section_twist: Optional[np.ndarray] = None
    jets: list = field(default_factory=list)

    @property
    def n_elements(self) -> int:
        return int(self.z_cut.size)

    def node_at(self, z: float) -> int:
        """Index of the node at span position ``z``."""
        i = int(np.argmin(np.abs(self.z - z)))
        if abs(self.z[i] - z) > 1e-9 * max(1.0, float(np.ptp(self.z))):
            raise ValueError(f"no node at z = {z}; nodes are at {self.z.tolist()}")
        return i


def _twist_sign(geometry) -> float:
    """``+1`` or ``-1``: the sign that turns a geometry's station twist into the nose-up twist.

    A ``BladeGeometry`` keeps its stations' twist in its own ``twist_sense`` (``"nose_up"``, the
    default, or ``"nose_down"``, which every windIO blade has) and places its cuts with the
    nose-up twist; ``interpolate(z)[1]`` is the station value, before that sign (bug JI-007).
    """
    sense = getattr(geometry, "twist_sense", "nose_up")
    if sense not in ("nose_up", "nose_down"):
        raise ValueError(f"twist_sense must be 'nose_up' or 'nose_down', got {sense!r}")
    return -1.0 if sense == "nose_down" else 1.0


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


class _JetCut:
    """A section jet read as a cut by the section provider's ``thin_walled_from_cut``.

    The jet's own members (``mid_surface()``, ``wall(label)``, ...) answer; ``offset``,
    the point section coordinates are measured from, is the pitch-axis point of the
    builder's cut on the ``"z"`` plane and the plane's origin (the axis point) on the
    ``"normal"`` plane.
    """

    def __init__(self, jet) -> None:
        self.jet = jet
        self.z = float(jet.z)
        if jet.plane == "z":
            self.offset = tuple(float(v) for v in jet.cut.offset)
        else:
            self.offset = (0.0, 0.0)

    def __getattr__(self, name):
        return getattr(self.jet, name)


class _JetGeometry:
    """``section_at(s)``: the jet at arc length ``s``, read as a cut (for the taper's two cuts)."""

    def __init__(self, probe, plane: str) -> None:
        self.probe, self.plane = probe, plane

    def section_at(self, s: float) -> _JetCut:
        return _JetCut(self.probe(float(s), self.plane))


class _RateCut:
    """A jet's cut carried a distance ``ds`` along the span at the jet's own rates.

    Each mid-surface vertex moves by ``ds`` times its span rate (``_vertex_rates``), less
    the rate of the point coordinates are measured from: on the ``"z"`` plane
    that is the pitch-axis point, which moves at the axis tangent's in-plane part
    ``d3[:2]`` per metre of arc; on the ``"normal"`` plane coordinates are measured from
    the axis point already.
    """

    def __init__(self, cut: "_JetCut", velocity: np.ndarray, ds: float) -> None:
        self._cut = cut
        self._velocity, self._ds = velocity, float(ds)
        self.z, self.offset = cut.z, cut.offset

    def mid_surface(self):
        import dataclasses

        mid = self._cut.mid_surface()
        return dataclasses.replace(mid, points=np.asarray(mid.points, float) + self._ds * self._velocity)

    def __getattr__(self, name):
        return getattr(self._cut, name)


class _RateGeometry:
    """``section_at(x)``: the jet's cut carried ``x - at`` along the span at its rates.

    The provider's ``section_taper`` reads two sections only through their midpoints and
    ``(end - start) / distance``, so cuts at ``at -+ h`` built this way give it the jet's
    rates exactly, whatever ``h``.
    """

    def __init__(self, jet, at: float) -> None:
        self.cut, self.at = _JetCut(jet), float(at)
        self.velocity = _vertex_rates(jet)

    def section_at(self, x: float) -> _RateCut:
        return _RateCut(self.cut, self.velocity, float(x) - self.at)


def _vertex_rates(jet) -> np.ndarray:
    """Span rate of each mid-surface vertex of ``jet`` in its coordinates, per metre of arc.

    A wall point's rate at fixed ``t`` carries a slide along the wall that no material
    point has (kernel decision 0041), so each run that holds a vertex gives only its
    normal rate ``v_n``: the vertex moves at ``v_n n`` on one run, and where runs meet (a
    web foot, the trailing edge) at the velocity that meets every run's normal rate
    (least squares).
    """
    rates = jet.rates()
    pts = np.asarray(jet.mid_surface().points, float)
    scale = max(1.0, float(np.abs(pts).max()))
    tol = 1e-7 * scale
    rows: list = [[] for _ in range(len(pts))]
    for name, run in jet.runs.items():
        rp = np.asarray(run.points, float)
        t = np.asarray(run.tangent, float)
        normal = np.column_stack([-t[:, 1], t[:, 0]])
        vn = np.asarray(rates.runs[name].normal, float)
        d = np.linalg.norm(pts[:, None, :] - rp[None, :, :], axis=2)
        for i in np.flatnonzero(d.min(1) <= tol):
            k = int(d[i].argmin())
            rows[i].append((normal[k], vn[k]))
    velocity = np.zeros_like(pts)
    for i, r in enumerate(rows):
        if not r:
            raise ValueError(f"mid-surface vertex {i} of the jet at s = {jet.placement.s:g} lies on no run")
        N = np.array([n for n, _ in r])
        b = np.array([v for _, v in r])
        velocity[i] = np.linalg.lstsq(N, b, rcond=1e-6)[0]
    if jet.plane == "z":
        velocity = velocity - np.asarray(jet.placement.frame, float)[2][:2]
    return velocity


def _has_rates(jet) -> bool:
    """The jet gives its span rates (protocol 0.3 and later)."""
    return hasattr(jet, "rates") and tuple(getattr(jet, "version", (0, 0))) >= (0, 3)


def _jet_stations(geometry, axis, n_elements, z_nodes, breaks):
    """Node arc lengths ``s`` and span positions ``z`` of a job read from section jets."""
    z0, z1 = geometry.stations[0].z, geometry.stations[-1].z

    def arc(z):
        return np.asarray(axis.arc_length(np.asarray(z, dtype=np.float64)), dtype=np.float64).reshape(-1)

    if z_nodes is not None:
        s = arc(_span_nodes(geometry, None, z_nodes))
    else:
        if n_elements is None or int(n_elements) < 1:
            raise ValueError("give n_elements (>= 1) or z_nodes")
        s_root, s_tip = arc([z0, z1])
        s = np.linspace(s_root, s_tip, int(n_elements) + 1)
    b = np.asarray(breaks, dtype=np.float64).ravel()
    if b.size and not np.all(np.isfinite(b)):
        raise ValueError("breaks must be finite span positions")
    b = b[(b > z0) & (b < z1)]
    s = _with_breaks(s, arc(b) if b.size else ())
    z = np.asarray(axis.z_at(s), dtype=np.float64).reshape(-1)
    z[[0, -1]] = np.clip(z[[0, -1]], z0, z1)
    return s, z


def _jet_element(jet, p0, p1):
    """The ``[twist]`` column (degrees) and ``(k_x0, k_y0, k_z0)`` of the element from ``p0`` to
    ``p1`` (job axes) that reads ``jet`` at its middle (module notes, Section jets)."""
    pl = jet.placement
    beta = 0.0
    if jet.plane == "normal":
        # turn the element's y onto the plane's u1, so its (y, z) are the section's (u1, u2)
        R0 = straight_frame(p0, p1, 0.0)
        u1 = blade_to_job(np.asarray(pl.basis, dtype=np.float64)[0])
        beta = float(np.degrees(np.arctan2(u1 @ R0[:, 2], u1 @ R0[:, 1])))
    R = straight_frame(p0, p1, beta)
    omega = blade_to_job(np.asarray(pl.frame, dtype=np.float64).T @ np.asarray(pl.kappa, dtype=np.float64))
    return beta, R.T @ omega


def _layered_from_cut(cut, layers_for, laminate_for, thickness_tol, section_id):
    """The cut's ``GeometrySection`` with one laminate per mid-surface segment (``laminate_for``).

    The layer keys and thicknesses come from ``layers_for(cut)`` (the geometry kernel's
    section jet's ``layer_assignment``) and the stacks, placed on the outer mould line, from the
    section model (``segment_laminates``); this only numbers them as
    ``thin_walled_from_cut`` numbers its walls, from the pitch-axis point.
    """
    segment_laminates, GeometrySection = section_import("thin_walled.from_geometry", "segment_laminates",
                                                        "GeometrySection")
    MidlineGeometry, MidlineWall = section_import("thin_walled", "MidlineGeometry", "MidlineWall")
    WallLaminate = section_import("thin_walled", "WallLaminate")
    mid = cut.mid_surface()
    # a jet's segments are its builder cut's, in the same order, so the cut's layers bind
    layers = layers_for(_builder_cut(cut))
    stacks = segment_laminates(cut, layers, laminate_for, thickness_tol)
    o = np.asarray(cut.offset, float)
    ids: Dict[Tuple[int, str], int] = {}
    lams: Dict[int, object] = {}
    stack_names: Dict[int, str] = {}
    held: Dict[int, str] = {}
    walls, names, layers, used = [], {}, {}, set()
    for k, (seg, (keys, lam)) in enumerate(zip(mid.segments, stacks), start=1):
        # skins and caps keep their outer face on the outer mould line, webs stay centred
        surface = "mid-plane" if cut.wall(seg.layers[-1]).kind == "web" else "top"
        key = (id(lam), surface)
        if key not in ids:
            lid = len(ids) + 1
            ids[key] = lid
            held[lid] = surface
            lams[lid] = WallLaminate(list(lam.plies), offset=float(lam.offset))
            stack_names[lid] = "+".join(keys)
        walls.append(MidlineWall(k, seg.start + 1, seg.end + 1, ids[key]))
        names[k] = seg.name
        layers[k] = tuple(keys)
        used.update((seg.start + 1, seg.end + 1))
    # a medial trailing edge: its bond walls, and the skins ahead of it pressed into their depth,
    # as the section model's thin_walled_from_cut builds them for the label jobs (bug JI-002)
    medial_trailing_edge = section_import("thin_walled.trailing_edge_bond", "medial_trailing_edge")
    seg_lam = [lams[w.laminate_id] for w in walls]
    te = medial_trailing_edge(cut, mid.points, mid.segments, lambda k: seg_lam[k], "pressed")
    for k, lam in te.pressed.items():
        lid = len(lams) + 1
        lams[lid] = WallLaminate(list(lam.plies), shear_correction=seg_lam[k].shear_correction, offset=float(lam.offset))
        stack_names[lid] = stack_names[walls[k].laminate_id] + " pressed"
        held[lid] = held[walls[k].laminate_id]
        walls[k] = MidlineWall(walls[k].wall_id, walls[k].start, walls[k].end, lid)
    for b in te.bond:
        lid = len(lams) + 1
        lams[lid] = WallLaminate(list(b.laminate.plies))
        stack_names[lid] = b.name
        held[lid] = "mid-plane"
        k = len(walls) + 1
        walls.append(MidlineWall(k, b.start + 1, b.end + 1, lid))
        names[k] = b.name
        layers[k] = (b.name,)
        used.update((b.start + 1, b.end + 1))
    P = np.asarray(te.points, float)
    points = {k + 1: tuple(p - o) for k, p in enumerate(P) if k + 1 in used}
    section = MidlineGeometry(points, walls, lams.keys(), section_id=section_id)
    return GeometrySection(section, lams, names, layers, stack_names, (float(o[0]), float(o[1])), float(cut.z),
                           held)


def _builder_cut(cut):
    """The builder cut whose layers ``layers_for`` reads: a jet's own cut, also under a
    ``_RateCut`` (the same segments, carried along the span)."""
    while isinstance(cut, _RateCut):
        cut = cut._cut
    return cut.jet.cut if isinstance(cut, _JetCut) else cut


def _job_split(taper, ids, element):
    """``taper`` with its split by laminate (``parts``) named by ``laminate.txt``'s ids (bug JI-005).

    ``section_taper_from_geometry`` numbers the split by the cut's wall stacks, as
    ``thin_walled_from_cut`` numbers the section's laminates; the job merges equal stacks into one
    laminate (``ids``: stack id to job id). Merged stacks have the same axial wall stiffness, so
    their shares add: ``C, Q = sum_l A_l parts[l]`` holds on the job's ids as on the stacks'.
    """
    if not taper.parts:
        return taper
    unknown = sorted(set(taper.parts) - set(ids))
    if unknown:
        raise ValueError(f"element {element}: the taper's split names wall stacks {unknown} that its section has not")
    parts: Dict[int, np.ndarray] = {}
    for lid, row in taper.parts.items():
        j = ids[lid]
        parts[j] = parts[j] + np.asarray(row, dtype=np.float64) if j in parts else np.asarray(row, dtype=np.float64)
    return replace(taper, parts=parts)


def _layered_taper(source, at, step, element, laminates, section_of):
    """Taper coupling of an element whose wall segments each have their own laminate (``laminate_for``).

    The section model's ``section_taper`` of the layered cuts at ``at -+ h`` (``source.section_at``,
    ``h = step``), on the element's own section ``element`` (the job's ``MidlineGeometry``, its
    walls numbered with the ids of ``laminate.txt``): each wall's inclination comes from the two
    cuts and its axial stiffness from the element's middle stack, so the split by laminate
    (``parts``, ``[Section_Taper_Laminate]``) names the job's laminates. If the cuts differ from
    the element's section in topology (points and walls) the step is halved, up to four times,
    as ``section_taper_from_geometry`` does.
    """
    section_taper = section_import("thin_walled.taper", "section_taper")
    MidlineGeometry, MidlineWall = section_import("thin_walled", "MidlineGeometry", "MidlineWall")
    h = float(step)
    for _ in range(5):
        a = section_of(source.section_at(at - h)).section
        b = section_of(source.section_at(at + h)).section
        if len(a.walls) == len(element.walls) and all((wa.start, wa.end) == (we.start, we.end)
                                                      for wa, we in zip(a.walls, element.walls)):
            start = MidlineGeometry(dict(a.points), [MidlineWall(wa.wall_id, wa.start, wa.end, we.laminate_id)
                                                     for wa, we in zip(a.walls, element.walls)],
                                    sorted({w.laminate_id for w in element.walls}), section_id=element.section_id)
            try:
                return section_taper(start, b, laminates, 2.0 * h)
            except ValueError:
                pass
        h *= 0.5
    raise ValueError(f"layered cuts either side of {at:g} differ in topology from the element's section; "
                     "no taper coupling (pass taper=False)")


def _shape_sections(geometry, z, z_cut, L, cuts, section_of, walls_around):
    """Sections and ``[Section_Taper_GBT]`` rows of elements that change shape (``taper="shape"``).

    Element ``e`` keeps section ``e + 1``, its middle cut; its neighbours, the cuts half and one
    element length either side (kept on the blade), are numbered from ``n + 1`` on, four per
    element and on that element's walls.
    """
    matched_sections = section_import("thin_walled", "matched_sections")
    n = len(cuts)
    at = {float(zc): section_of(cut, e + 1) for e, (zc, cut) in enumerate(zip(z_cut, cuts))}
    built, rows = {}, {}
    for e in range(n):
        stations = []
        for k in (-1.0, -0.5, 0.0, 0.5, 1.0):
            zs = float(np.clip(z_cut[e] + k * (z[e + 1] - z[e]), z[0], z[-1]))
            near = min(at, key=lambda q: abs(q - zs))
            if abs(near - zs) > 1e-9 * max(1.0, float(z[-1] - z[0])):
                near = zs
                at[near] = section_of(geometry.section_at(near), 0)
            stations.append(at[near])
        try:
            same = matched_sections(stations, walls_around)
        except ValueError as exc:
            raise ValueError(f"element {e} (z = {z[e]:g} to {z[e + 1]:g}): {exc}") from exc
        ids = tuple(n + 4 * e + k for k in (1, 2, 3, 4))
        built[e + 1] = same[2]
        built.update(zip(ids, same[:2] + same[3:]))
        rows[e] = (ids, 0.5 * float(L[e]))
    return built, rows


#: chord rate (m per metre of span) above which a job warns of its taper coupling. It is only a
#: trigger: below it the coupling is not known to be good (R15, taper coupling)
TAPER_CHORD_RATE = 0.75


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
    taper: Union[bool, str] = True,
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
    probe: Optional[Callable[[float, str], object]] = None,
    axis: Optional[object] = None,
    plane: str = "z",
    initial_curvature: bool = True,
    walls_around: Optional[int] = None,
    junctions: str = "points",
    section_mesher: Optional[Callable[..., object]] = None,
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
    taper : bool or "shape"
        Write each element's taper (Resal) coupling to ``section_taper.txt`` (default):
        the walls' inclination along the span, from thin-walled cuts just either side of
        the element's mid-point (``section_taper_from_geometry``), for ``kind="2d"`` too.
        Off, each element is a prismatic beam of its mid-span section.
        ``"shape"`` (GBT elements with ``gbt_modes``) gives each element a section that changes
        shape along it instead (``[Section_Taper_GBT]``): the cuts at its ends and one element
        length either side of its middle are read on its own cut's walls (the section model's
        ``matched_sections``), so that bending, shear and torsion distort the section. It takes
        ``laminate_for`` too. The cuts turn with the blade, so no pretwist rate is written.
    n_sub : int
        Thin-walled wall subdivision (``[Section_Mesh]``).
    mesh_options : mapping, optional
        Keyword arguments of ``solid_sections.section_mesh`` for ``kind="2d"``
        (``element_size``, ``rows_per_ply``).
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
        ``laminates`` may be empty. With ``taper`` on, each element's taper coupling is the
        section model's ``section_taper`` of the layered cuts either side of its middle, on
        its own section's laminates (``_layered_taper``); up to 0.8.0 it was refused. See R15
        (taper coupling) for its error.
    layers_for : callable, optional
        ``layers_for(cut)``, the layer keys and thicknesses of each mid-surface segment of
        a cut, with ``laminate_for``: the geometry kernel's section jet at the cut's arc
        length, ``lambda cut: probe(field, axis.arc_length([cut.z])[0]).layer_assignment(extents)``
        for its layer extents (``layer_extents_from_windio``, or built by hand), whose cut is
        the same builder cut. This package does not import the kernel.
    probe : callable, optional
        ``probe(s, plane)``, the geometry kernel's section jet at arc length ``s``
        (``functools.partial(implicit_geometry_kernel.blade.probe, BladeField(geometry))``):
        stations, pretwist, curvature, sections and taper are then read from the blade
        field (module notes, Section jets). Needs ``axis``.
    axis : object, optional
        The reference axis, with ``arc_length(z)``, ``z_at(s)`` and ``point(z)``
        (``implicit_geometry_kernel.blade.reference_axis(geometry)``), with ``probe``.
    plane : {"z", "normal"}
        The plane each jet is read in, with ``probe``: of constant ``z`` (default) or
        normal to the reference axis.
    initial_curvature : bool
        With ``probe``, write the jet's bending curvatures as each element's ``k_y0`` and
        ``k_z0`` (default). Off, only the twist rate is written, as on the cut path.
    walls_around : int, optional
        With ``taper="shape"``, draw each section's outline with about this many straight
        walls. By default it keeps the cut's own, which can be hundreds: the modes' cost grows
        with their square. On cuts of 500 walls, 60 keep the section stiffness within 1 %.
    junctions : {"points", "faces"}
        Where the walls of thin-walled sections end (``[Section_Junctions]``): at the section
        points (default), or at the faces of the walls they meet, so that the material where
        walls overlap counts once (the section model's ``thin_walled.junctions``).
    section_mesher : callable, optional
        The geometry kernel's section mesher for ``kind="2d"``,
        ``implicit_geometry_kernel.mesh.section_solid_mesh`` (kernel 0.9.18 or later;
        this package does not import the kernel). Without it the cuts are meshed by the
        section provider's own mesher, which is deprecated and goes once the kernel's
        meshes every blade section, not before 0.9.0. Until then it is the way round a
        section that the kernel's mesher refuses.

    Returns
    -------
    BladeBeamJob
    """
    laminates = region_laminates(laminates)
    if kind not in ("thin_walled", "2d"):
        raise ValueError(f"kind must be 'thin_walled' or '2d', got {kind!r}")
    if junctions not in JUNCTIONS:
        raise ValueError(f"junctions must be one of {JUNCTIONS}, got {junctions!r}")
    if junctions != "points" and kind != "thin_walled":
        raise ValueError("junctions is an option of thin-walled sections")
    if section_mesher is not None and kind != "2d":
        raise ValueError("section_mesher meshes the sections of kind='2d'")
    if (laminate_for is None) != (layers_for is None):
        raise ValueError("laminate_for and layers_for go together: give both or neither")
    if laminate_for is not None:
        if kind != "thin_walled":
            raise ValueError("laminate_for (one laminate per wall segment) needs kind='thin_walled'")
    from onedfem.pre_processing import ElementFactory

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
    shape = taper == "shape"
    if isinstance(taper, str) and not shape:
        raise ValueError(f"taper must be True, False or 'shape', got {taper!r}")
    if shape and not (gbt and gbt_modes and kind == "thin_walled" and probe is None):
        raise ValueError("taper='shape' needs GBT elements with gbt_modes on thin-walled sections, cut without probe")
    if walls_around is not None and not shape:
        raise ValueError("walls_around goes with taper='shape'")
    jets: list = []
    s_nodes = curvature = section_twist = None
    if probe is not None:
        if axis is None:
            raise ValueError("probe needs axis (the reference axis: arc_length, z_at, point)")
        if plane not in ("z", "normal"):
            raise ValueError(f"plane must be 'z' or 'normal', got {plane!r}")
        if kind == "2d" and plane != "z":
            raise ValueError("kind='2d' meshes the builder's walls at the jet's span position; use plane='z'")
        s_nodes, z = _jet_stations(geometry, axis, n_elements, z_nodes, breaks)
    elif plane != "z":
        raise ValueError("plane='normal' reads section jets: give probe and axis")
    else:
        z = _span_nodes(geometry, n_elements, z_nodes, breaks)
    n = z.size - 1
    stations = [geometry.interpolate(float(zi)) for zi in z]
    # the stations' twist in the geometry's own sense, placed nose up (bug JI-007)
    twist = _twist_sign(geometry) * np.array([s[1] for s in stations])
    if probe is None:
        nodes = np.array([[zi, s[3][0], s[3][1]] for zi, s in zip(z, stations)], dtype=np.float64)
        L = np.linalg.norm(np.diff(nodes, axis=0), axis=1)
        k_x0 = -np.radians(np.diff(twist)) / L if pretwist and not shape else np.zeros(n)
        z_cut = 0.5 * (z[:-1] + z[1:])
        cuts = [geometry.section_at(float(zc)) for zc in z_cut]
    else:
        points = np.asarray(axis.point(z), dtype=np.float64).reshape(-1, 3)
        nodes = np.array([blade_to_job(p) for p in points])
        L = np.diff(s_nodes)                      # arc length of each element
        jets = [probe(float(sm), plane) for sm in 0.5 * (s_nodes[:-1] + s_nodes[1:])]
        z_cut = np.array([float(j.z) for j in jets])
        section_twist = np.zeros(n)
        curvature = np.zeros((n, 3))
        for e, jet in enumerate(jets):
            section_twist[e], curvature[e] = _jet_element(jet, nodes[e], nodes[e + 1])
        if not pretwist:
            curvature[:, 0] = 0.0
        if not initial_curvature:
            curvature[:, 1:] = 0.0
        k_x0 = curvature[:, 0].copy()
        cuts = [_JetCut(j) if kind == "thin_walled" else j.cut for j in jets]

    if os.path.isdir(job_dir):
        shutil.rmtree(job_dir)
    os.makedirs(job_dir)

    def write(name, text):
        with open(os.path.join(job_dir, name), "w", encoding="utf-8") as fh:
            fh.write(text)

    sections: Dict[int, object] = {}
    if kind == "thin_walled":
        from onedfem.pre_processing import format_laminate_file, format_section_geometry
        thin_walled_from_cut = section_import("thin_walled", "thin_walled_from_cut")
        MidlineGeometry, MidlineWall = section_import("thin_walled", "MidlineGeometry", "MidlineWall")

        lam_ids: Dict[object, int] = {}
        lam_by_id: Dict[int, object] = {}
        held: Dict[int, str] = {}         # the surface each laminate keeps when a ply thickens
        renumbered: Dict[int, MidlineGeometry] = {}
        job_ids: Dict[int, Dict[int, int]] = {}   # each section's cut laminate ids to laminate.txt's

        def section_of(cut, sid):
            if laminate_for is not None:
                return _layered_from_cut(cut, layers_for, laminate_for, thickness_tol, sid)
            return thin_walled_from_cut(cut, laminates, library, thickness_tol=thickness_tol, section_id=sid)

        if shape:
            built, shapes = _shape_sections(geometry, z, z_cut, L, cuts, section_of, walls_around)
        else:
            built = {e + 1: section_of(cut, e + 1) for e, cut in enumerate(cuts)}
        for sid, g in built.items():
            local = {}
            for lid, lam in g.laminates.items():
                surface = g.fixed_surfaces.get(lid, "mid-plane")
                key = (_laminate_key(lam), surface)
                if key not in lam_ids:
                    lam_ids[key] = len(lam_ids) + 1
                    lam_by_id[lam_ids[key]] = lam
                    held[lam_ids[key]] = surface
                local[lid] = lam_ids[key]
            job_ids[sid] = local
            sec = g.section
            walls = [MidlineWall(w.wall_id, w.start, w.end, local[w.laminate_id]) for w in sec.walls]
            renumbered[sid] = MidlineGeometry(dict(sec.points), walls, sorted(set(local.values())), section_id=sid)
            if sid <= n:
                sections[sid] = g
        write("laminate.txt", format_laminate_file(lam_by_id, held))
        write("section_geometry.txt", format_section_geometry(
            renumbered, {sid: n_sub for sid in renumbered},
            junctions=None if junctions == "points" else {sid: junctions for sid in renumbered}))
    else:
        write_section_mesh_2d = section_import("solid", "write_section_mesh_2d")
        if section_mesher is None:
            warnings.warn("blade_beam_job(kind='2d') without section_mesher uses the section provider's own mesher, which "
                          "is deprecated and goes once the kernel's takes every blade section, not before 0.9.0: pass "
                          "section_mesher=implicit_geometry_kernel.mesh.section_solid_mesh",
                          DeprecationWarning, stacklevel=2)
            mesh_cut = section_import("solid.from_geometry", "section_mesh_from_cut")
        else:
            mesh_cut = functools.partial(section_mesh, mesher=section_mesher)
        SolidMaterial = section_import("solid", "SolidMaterial")

        shared: Dict[object, SolidMaterial] = {}
        for value in list(laminates.values()) + list((library or {}).values()):
            for ply in getattr(value, "plies", ()):
                shared.setdefault(ply.material, SolidMaterial.from_ply(ply.material))
        opts = dict(mesh_options or {})
        for e, cut in enumerate(cuts):
            sections[e + 1] = mesh_cut(cut, laminates, library=library, thickness_tol=thickness_tol, materials=shared,
                                       section_id=e + 1, **opts)
        write_section_mesh_2d(os.path.join(job_dir, "section_mesh_2d.txt"), sections)
        # the laminates of the meshes' ply tags, where every cut numbers them alike: the ply
        # thicknesses reported beside layup sensitivities
        by_id: Dict[int, object] = {}
        if all(by_id.setdefault(int(lid), lam) is lam
               for m in sections.values() for lid, lam in (getattr(m, "laminates", None) or {}).items()) and by_id:
            from onedfem.pre_processing import format_laminate_file

            write("laminate.txt", format_laminate_file(by_id))

    write("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
          + "".join(f"{i} {x!r} {y!r} {zz!r}\n" for i, (x, y, zz) in enumerate(nodes.tolist())))
    warp_col, warp = (" [warping]", " 1") if benscoter or gbt else ("", "")
    turned = section_twist is not None and bool(np.any(section_twist != 0.0))
    twist_col = " [twist]" if turned else ""
    write("element.txt",
          "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
          f"[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]{warp_col}{twist_col}\n"
          + "".join(f"{e} {e} {e + 1} {element_type} 2 2 2 2 2 2 2{warp}"
                    + (f" {float(section_twist[e])!r}" if turned else "") + "\n" for e in range(n)))
    k_all = curvature if curvature is not None else np.column_stack([k_x0, np.zeros((n, 2))])
    if np.any(k_all != 0.0):
        write("precurvature.txt", "[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n"
              + "".join(f"{e} " + " ".join(repr(float(v)) for v in k) + "\n" for e, k in enumerate(k_all)))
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
    if shape:
        from onedfem.pre_processing import format_section_taper_file

        write("section_taper.txt", format_section_taper_file({}, tapers_gbt=shapes))
    elif taper:
        from onedfem.pre_processing import format_section_taper_file
        section_taper_from_geometry = section_import("thin_walled", "section_taper_from_geometry")

        chord_rate = np.abs(np.diff([float(s[0]) for s in stations])) / L
        steep = np.flatnonzero(chord_rate > TAPER_CHORD_RATE)
        if steep.size:
            warnings.warn(f"elements {steep.tolist()} change chord by up to {float(chord_rate.max()):.2f} m per metre of "
                          f"span, more than {TAPER_CHORD_RATE} m per metre. The taper coupling is first order in the walls' "
                          "slope: run the job with and without it (taper=False) and use a shell model where the "
                          "deflections differ by more than a tenth (R15)",
                          stacklevel=2)

        for e, zc in enumerate(z_cut):
            # a 2D section's taper also carries its rates in the mesh's ply numbering (contract 3.2)
            plies = {"ply_laminates": sections[e + 1].laminates} if kind == "2d" else {}
            if probe is not None and kind == "thin_walled":
                # a rate per metre of arc: the jet's own span rates, or two jets either side of
                # the element's middle for a jet that has none
                at = 0.5 * float(s_nodes[e] + s_nodes[e + 1])
                source = _RateGeometry(jets[e], at) if _has_rates(jets[e]) else _JetGeometry(probe, plane)
            else:
                source, at = geometry, float(zc)
            if laminate_for is not None:
                tapers[e] = _layered_taper(source, at, 1e-3 * float(L[e]), renumbered[e + 1], lam_by_id,
                                           functools.partial(lambda cut, sid: section_of(cut, sid), sid=e + 1))
            else:
                tapers[e] = section_taper_from_geometry(source, at, laminates, 1e-3 * float(L[e]), library,
                                                        thickness_tol=thickness_tol, **plies)
                if kind == "thin_walled":
                    tapers[e] = _job_split(tapers[e], job_ids[e + 1], e)
        write("section_taper.txt", format_section_taper_file(tapers))
    job = BladeBeamJob(job_dir, kind, z, nodes, z_cut, twist, k_x0, sections, element_type, tapers=tapers,
                       s=s_nodes, curvature=curvature, section_twist=section_twist, jets=jets)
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
