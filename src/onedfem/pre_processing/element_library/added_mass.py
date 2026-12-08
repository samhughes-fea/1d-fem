# pre_processing/element_library/added_mass.py
"""Added mass in water as a labelled strip-heave model.

This is a potential-flow model, not a measured frequency in water. No still-water
frequency, hydrodynamic coefficient, or empirical factor is implied or fitted.

Labelled model
    ``strip_heave``: two-dimensional unbounded-fluid added mass of a flat plate
    (thin-airfoil heave), applied as a consistent mass on the section-normal
    (heave) translation only. Edgewise (chordwise) added mass of a thin plate is
    left at zero. Axial, torsion, and extra DOFs (warping, GBT) carry none.

Formula
    Per unit span, ``m_a' = rho_fluid * pi * (chord / 2)**2``
    ``         = rho_fluid * pi * chord**2 / 4``.

Source
    Newman, J. N. (1977). *Marine Hydrodynamics*. MIT Press, Cambridge, MA.
    Two-dimensional added mass of a flat plate of chord ``c = 2b`` for motion
    normal to the plate is ``rho * pi * b**2`` per unit span (the circumscribed
    cylinder). Theodorsen, T. (1935). *General Theory of Aerodynamic Instability
    and the Mechanism of Flutter*, NACA Report 496: the apparent mass of a thin
    airfoil of semi-chord ``b`` is ``rho * pi * b**2`` per unit span.

Where the plate sits
    The added mass acts at the plate's mid-chord, normal to the plate (Newman's
    flat plate is symmetric about its mid-chord, so the heave force of a rigid
    heave acceleration passes through it). Each element may carry its own
    ``chord``, the mid-chord point ``midchord`` and the chord direction
    ``chord_direction``. Both are section-plane components in the blade frame B
    of the suite's geometry kernel, ``(X, Y)``: ``X`` flapwise towards the
    suction side, ``Y`` edgewise towards the trailing edge. ``midchord`` is
    measured from the beam axis, in metres; ``chord_direction`` points from the
    leading edge to the trailing edge. 1d-fem reads them in the element's section
    axes, where B's ``(X, Y)`` is the element's ``(z, y)`` (``onedfem.sections``),
    and turns them with the element's frame. The heave direction is the plate
    normal ``n = e_x x t`` (``t`` the chord direction); with no
    ``chord_direction`` it is the element's local ``heave_local_axis``, as before.

Weak form
    The heave of the mid-chord point ``r`` is ``h = n . (u + theta x r)``
    ``= n . u + (r x n) . theta``, so ``Phi_h = n^T N_u + (r x n)^T N_theta``
    with ``N_u`` and ``N_theta`` the translation and rotation rows of the
    element's own field interpolation (Hermite bending for Euler-Bernoulli,
    linear otherwise), rotated to global DOFs by the node frames, and
    ``M_a += Phi_h.T @ Phi_h * m_a' * w_g * detJ`` at Gauss points,
    ``detJ = L/2``. A mid-chord point off the beam axis along the chord couples
    heave and torsion (``r x n`` is along the beam axis). Straight elements
    only (rotated and twisted allowed); a curved element raises.

Rotary added inertia (``rotary_inertia = true``, off by default)
    The plate's own added moment of inertia about its mid-chord for pitch
    about the span, ``I_a' = rho_fluid * pi * b**4 / 8``
    ``= rho_fluid * pi * chord**4 / 128`` per unit span (Newman 1977, the flat
    plate as the limit of an ellipse, ``m_66 = rho pi (a**2 - b**2)**2 / 8``
    with the thickness ``b -> 0``). About the mid-chord a flat plate has no
    heave-pitch cross term, so the two act separately: the pitch of the plate
    is the section's rotation about the beam axis, ``alpha = e_x . theta``
    (``e_x`` the element axis), and
    ``M_a += Phi_a.T @ Phi_a * I_a' * w_g * detJ`` with
    ``Phi_a = e_x^T N_theta``. The pitch is the same at every point of a rigid
    section, so ``I_a'`` sits on the torsion DOFs whatever the plate's offset.

The default is off: no ``[AddedMass]`` block, or ``model`` unset, leaves the
structural mass unchanged.

Public API
----------
STRIP_HEAVE_FORMULA, STRIP_HEAVE_SOURCE, STRIP_PITCH_FORMULA, STRIP_PITCH_SOURCE,
AddedMass, AddedMassGaussPointData, AddedMassObject,
strip_heave_added_mass_per_length, strip_pitch_added_inertia_per_length,
element_added_mass, added_mass_from_settings, added_mass_per_element.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import numpy.typing as npt

from onedfem.pre_processing.element_library.beam_load_interpolation import beam_field_interpolation
from onedfem.pre_processing.element_library.element_frame import node_dof_rotation

__all__ = [
    "STRIP_HEAVE_FORMULA",
    "STRIP_HEAVE_SOURCE",
    "STRIP_PITCH_FORMULA",
    "STRIP_PITCH_SOURCE",
    "AddedMass",
    "AddedMassGaussPointData",
    "AddedMassObject",
    "strip_heave_added_mass_per_length",
    "strip_pitch_added_inertia_per_length",
    "element_added_mass",
    "added_mass_from_settings",
    "added_mass_per_element",
]

STRIP_HEAVE_MODEL = "strip_heave"

STRIP_HEAVE_FORMULA = "rho_fluid * pi * (chord/2)**2"

STRIP_HEAVE_SOURCE = (
    "Newman, J. N. (1977). Marine Hydrodynamics. MIT Press. "
    "Two-dimensional added mass of a flat plate of chord c = 2b for motion "
    "normal to the plate is rho * pi * b**2 per unit span. "
    "Theodorsen, T. (1935). NACA Report 496: apparent mass of a thin airfoil "
    "of semi-chord b is rho * pi * b**2 per unit span."
)

STRIP_PITCH_FORMULA = "rho_fluid * pi * (chord/2)**4 / 8"

STRIP_PITCH_SOURCE = (
    "Newman, J. N. (1977). Marine Hydrodynamics. MIT Press. Added moment of "
    "inertia of an ellipse about its centre, rho * pi * (a**2 - b**2)**2 / 8 per "
    "unit span; the flat plate of half-chord b (thickness to zero) gives "
    "rho * pi * b**4 / 8, with no heave-pitch cross term about the mid-chord."
)


def strip_heave_added_mass_per_length(rho_fluid: float, chord: float) -> float:
    """Heave added mass per unit span of a 2-D flat plate of chord ``chord``.

    ``m_a' = rho_fluid * pi * (chord / 2)**2``. ``rho_fluid`` and ``chord`` are
    supplied by the caller; this function does not choose seawater density or a
    blade chord.
    """
    rho = float(rho_fluid)
    c = float(chord)
    if rho < 0.0:
        raise ValueError(f"rho_fluid must be >= 0, got {rho_fluid!r}")
    if c < 0.0:
        raise ValueError(f"chord must be >= 0, got {chord!r}")
    return rho * np.pi * (c / 2.0) ** 2


def strip_pitch_added_inertia_per_length(rho_fluid: float, chord: float) -> float:
    """Pitch added inertia per unit span of a 2-D flat plate about its mid-chord.

    ``I_a' = rho_fluid * pi * (chord / 2)**4 / 8`` (kg m**2 / m). ``rho_fluid``
    and ``chord`` are the caller's.
    """
    rho = float(rho_fluid)
    c = float(chord)
    if rho < 0.0:
        raise ValueError(f"rho_fluid must be >= 0, got {rho_fluid!r}")
    if c < 0.0:
        raise ValueError(f"chord must be >= 0, got {chord!r}")
    return rho * np.pi * (c / 2.0) ** 4 / 8.0


def _section_pair(value, name: str) -> Tuple[float, float]:
    pair = np.asarray(value, dtype=np.float64).reshape(-1)
    if pair.shape != (2,) or not np.all(np.isfinite(pair)):
        raise ValueError(f"{name} must be two finite numbers (X, Y) in B; got {value!r}")
    return float(pair[0]), float(pair[1])


@dataclass(frozen=True)
class AddedMass:
    """Labelled strip-heave added mass of one section: fluid density, chord, and where the plate sits.

    ``mass_per_length`` is always the Newman/Theodorsen plate formula from
    ``rho_fluid`` and ``chord``. It is not a measured still-water frequency.

    ``midchord`` is the plate's mid-chord point from the beam axis and
    ``chord_direction`` its leading-to-trailing-edge direction, both ``(X, Y)``
    section-plane components in the blade frame B (module notes). The default
    ``midchord`` ``(0, 0)`` puts the plate on the beam axis. With
    ``chord_direction`` unset the heave direction is ``heave_local_axis``;
    with it set, the plate normal, and ``heave_local_axis`` is not used.
    ``rotary_inertia`` adds the plate's pitch added inertia about its
    mid-chord (module notes); it is off by default.
    """

    rho_fluid: float
    chord: float
    heave_local_axis: str = "z"
    model: str = STRIP_HEAVE_MODEL
    midchord: Tuple[float, float] = (0.0, 0.0)
    chord_direction: Optional[Tuple[float, float]] = None
    rotary_inertia: bool = False

    def __post_init__(self):
        axis = str(self.heave_local_axis).strip().lower()
        if axis not in ("y", "z"):
            raise ValueError(f"heave_local_axis must be 'y' or 'z', got {self.heave_local_axis!r}")
        object.__setattr__(self, "heave_local_axis", axis)
        model = str(self.model).strip().lower()
        if model != STRIP_HEAVE_MODEL:
            raise ValueError(
                f"added-mass model must be {STRIP_HEAVE_MODEL!r} (the labelled strip-heave "
                f"plate formula); got {self.model!r}"
            )
        object.__setattr__(self, "model", model)
        object.__setattr__(self, "rho_fluid", float(self.rho_fluid))
        object.__setattr__(self, "chord", float(self.chord))
        if self.rho_fluid < 0.0:
            raise ValueError(f"rho_fluid must be >= 0, got {self.rho_fluid!r}")
        if self.chord < 0.0:
            raise ValueError(f"chord must be >= 0, got {self.chord!r}")
        object.__setattr__(self, "midchord", _section_pair(self.midchord, "midchord"))
        object.__setattr__(self, "rotary_inertia", _flag(self.rotary_inertia, "rotary_inertia"))
        if self.chord_direction is not None:
            t = np.asarray(_section_pair(self.chord_direction, "chord_direction"))
            norm = float(np.linalg.norm(t))
            if norm == 0.0:
                raise ValueError("chord_direction must not be zero")
            object.__setattr__(self, "chord_direction", (float(t[0] / norm), float(t[1] / norm)))

    def heave_and_offset_local(self) -> Tuple[np.ndarray, np.ndarray]:
        """The heave direction ``n`` and the mid-chord point ``r`` in element section axes ``(x, y, z)``.

        B's section components ``(X, Y)`` are the element's ``(z, y)``.
        """
        r = np.array([0.0, self.midchord[1], self.midchord[0]])
        if self.chord_direction is None:
            n = np.zeros(3)
            n[_heave_index(self.heave_local_axis)] = 1.0
            return n, r
        t = np.array([0.0, self.chord_direction[1], self.chord_direction[0]])
        return np.cross([1.0, 0.0, 0.0], t), r

    @property
    def mass_per_length(self) -> float:
        """``rho_fluid * pi * (chord/2)**2`` (kg/m)."""
        return strip_heave_added_mass_per_length(self.rho_fluid, self.chord)

    @property
    def inertia_per_length(self) -> float:
        """``rho_fluid * pi * (chord/2)**4 / 8`` (kg m**2/m) with ``rotary_inertia``, else 0."""
        if not self.rotary_inertia:
            return 0.0
        return strip_pitch_added_inertia_per_length(self.rho_fluid, self.chord)

    @property
    def formula(self) -> str:
        if self.rotary_inertia:
            return f"{STRIP_HEAVE_FORMULA}; pitch {STRIP_PITCH_FORMULA}"
        return STRIP_HEAVE_FORMULA

    @property
    def source(self) -> str:
        if self.rotary_inertia:
            return f"{STRIP_HEAVE_SOURCE} {STRIP_PITCH_SOURCE}"
        return STRIP_HEAVE_SOURCE


@dataclass
class AddedMassGaussPointData:
    """One Gauss station of the strip-heave added-mass operator.

    ``Phi_heave`` (n,) maps global element DOFs to the heave of the mid-chord
    point; ``direction`` (3,) is that heave axis and ``offset`` (3,) the
    mid-chord point from the beam axis, both in global coordinates.
    ``Phi_pitch`` (n,) maps them to the plate's pitch about the element axis
    and ``inertia_per_length`` is its rotary added inertia (0 when off).
    """

    xi: float
    weight: float
    jacobian: float
    direction: npt.NDArray[np.float64]
    Phi_heave: npt.NDArray[np.float64]
    mass_per_length: float
    offset: npt.NDArray[np.float64] = field(default_factory=lambda: np.zeros(3))
    Phi_pitch: Optional[npt.NDArray[np.float64]] = None
    inertia_per_length: float = 0.0


@dataclass
class AddedMassObject:
    """Strip-heave added-mass matrix of one element (global DOFs), with Gauss data."""

    element_id: int
    model: AddedMass
    M_a: npt.NDArray[np.float64]
    gauss_data: List[AddedMassGaussPointData] = field(default_factory=list)


def _flag(value, name: str) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, str) and value.strip().lower() in ("true", "false"):
        return value.strip().lower() == "true"
    raise ValueError(f"{name} must be true or false, got {value!r}")


def _heave_index(axis: str) -> int:
    return 1 if axis == "y" else 2


def _twist_rotation(R0: np.ndarray, R1: np.ndarray):
    """``R(t)``, ``t`` in [0, 1]: ``R0`` turned about its ``x`` by ``t`` times the twist to ``R1``."""
    beta = float(np.arctan2(R0[:, 2] @ R1[:, 1], R0[:, 1] @ R1[:, 1]))

    def R(t: float) -> np.ndarray:
        c, s = np.cos(beta * t), np.sin(beta * t)
        return R0 @ np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])

    return R


def element_added_mass(
    element,
    p0: npt.ArrayLike,
    p1: npt.ArrayLike,
    model: AddedMass,
    R0: Optional[np.ndarray] = None,
    R1: Optional[np.ndarray] = None,
    n_dof: Optional[int] = None,
    n_gauss: int = 4,
) -> AddedMassObject:
    """Strip-heave added mass of one straight element from ``p0`` to ``p1`` (global).

    The plate's chord, mid-chord point and heave direction are ``model``'s
    (module notes); they are constant along the element. Frames default to the element's own (``_frame_R0`` / ``_frame_R1``), else global
    axes. ``n_dof`` defaults to the element's DOF count; DOFs past the first 12
    get no added mass. Curved elements raise.
    """
    if getattr(element, "_frame_arc", None) is not None:
        raise NotImplementedError(
            f"Element {element.element_id}: strip-heave added mass is not available "
            "for curved elements"
        )
    kind = getattr(element, "bending_interpolation", None)
    if kind not in ("hermite", "linear"):
        raise NotImplementedError(
            f"Element {element.element_id}: strip-heave added mass is a beam model; "
            f"{type(element).__name__} has no bending interpolation"
        )
    p0 = np.asarray(p0, dtype=np.float64)
    p1 = np.asarray(p1, dtype=np.float64)
    if R0 is None:
        R0 = getattr(element, "_frame_R0", None)
    R0 = np.eye(3) if R0 is None else np.asarray(R0, dtype=np.float64)
    if R1 is None:
        R1 = getattr(element, "_frame_R1", None)
    R1 = R0 if R1 is None else np.asarray(R1, dtype=np.float64)
    if n_dof is None:
        n_dof = int(np.asarray(element.assemble_global_dof_indices()).size)
    L = float(np.linalg.norm(p1 - p0))
    T = node_dof_rotation(R0, R1, n_dof)
    Rt = _twist_rotation(R0, R1)
    n_loc, r_loc = model.heave_and_offset_local()
    m_a = model.mass_per_length
    i_a = model.inertia_per_length

    M_a = np.zeros((n_dof, n_dof))
    cache: List[AddedMassGaussPointData] = []
    xg, wg = np.polynomial.legendre.leggauss(n_gauss)
    detJ = 0.5 * L
    for xi, w in zip(xg, wg):
        t = 0.5 * (1.0 + xi)
        Rs = Rt(t)
        N = beam_field_interpolation(xi, L, kind)
        F = np.zeros((6, n_dof))
        F[:, :12] = N
        F = np.vstack([R0 @ F[:3], R0 @ F[3:]]) @ T
        direction = Rs @ n_loc
        offset = Rs @ r_loc
        Phi_h = direction @ F[:3] + np.cross(offset, direction) @ F[3:]
        M_a += w * detJ * m_a * np.outer(Phi_h, Phi_h)
        Phi_p = Rs[:, 0] @ F[3:]
        if i_a:
            M_a += w * detJ * i_a * np.outer(Phi_p, Phi_p)
        cache.append(
            AddedMassGaussPointData(
                xi=float(xi),
                weight=float(w),
                jacobian=detJ,
                direction=direction.copy(),
                Phi_heave=Phi_h.copy(),
                mass_per_length=m_a,
                offset=offset.copy(),
                Phi_pitch=Phi_p.copy(),
                inertia_per_length=i_a,
            )
        )
    return AddedMassObject(
        element_id=int(element.element_id),
        model=model,
        M_a=0.5 * (M_a + M_a.T),
        gauss_data=cache,
    )


def _settings(simulation_settings: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    cfg = (simulation_settings or {}).get("added_mass") or {}
    model = cfg.get("model")
    rho = cfg.get("rho_fluid")
    chord = cfg.get("chord")
    if model is None and rho is None and chord is None:
        return None
    label = STRIP_HEAVE_MODEL if model is None else str(model).strip().lower()
    if label != STRIP_HEAVE_MODEL:
        raise ValueError(
            f"[AddedMass] model must be {STRIP_HEAVE_MODEL!r} (Newman/Theodorsen "
            f"strip heave); got {model!r}"
        )
    if rho is None or chord is None:
        raise ValueError(
            "[AddedMass] strip_heave needs rho_fluid and chord (the labelled "
            f"formula is {STRIP_HEAVE_FORMULA}; no coefficient is invented)"
        )
    out = {**cfg, "model": label}
    out["rotary_inertia"] = _flag(cfg.get("rotary_inertia", False), "[AddedMass] rotary_inertia")
    return out


def _per_element(value, n: int, width: int, name: str) -> np.ndarray:
    """``value`` broadcast to ``(n,)`` (``width`` 0) or ``(n, width)``; one value or one per element."""
    a = np.asarray(value, dtype=np.float64)
    one = () if width == 0 else (width,)
    if a.shape == one:
        return np.broadcast_to(a, (n, *one)).copy()
    if a.shape == (n, *one):
        return a.copy()
    raise ValueError(
        f"[AddedMass] {name} must have shape {one or 'scalar'} or {(n, *one)} "
        f"(one per element); got {a.shape}"
    )


def added_mass_from_settings(simulation_settings: Dict[str, Any]) -> Optional[AddedMass]:
    """The ``[AddedMass]`` settings as one ``AddedMass``, or None when the model is off.

    Off when the block is absent, or when ``model``, ``rho_fluid`` and ``chord``
    are all unset. ``model = strip_heave`` with ``rho_fluid`` and ``chord`` turns
    it on. No seawater density or chord is filled in. ``midchord``,
    ``chord_direction`` (B section components, module notes) and
    ``rotary_inertia`` (default false) are optional. A
    setting given per element is refused here; use ``added_mass_per_element``.
    """
    cfg = _settings(simulation_settings)
    if cfg is None:
        return None
    for key, width in (("chord", 0), ("midchord", 2), ("chord_direction", 2)):
        value = cfg.get(key)
        if value is not None and np.ndim(value) > (0 if width == 0 else 1):
            raise ValueError(
                f"[AddedMass] {key} is given per element; read it with added_mass_per_element"
            )
    return AddedMass(
        rho_fluid=float(cfg["rho_fluid"]),
        chord=float(cfg["chord"]),
        heave_local_axis=str(cfg.get("heave_local_axis") or "z"),
        model=cfg["model"],
        midchord=tuple(cfg.get("midchord") or (0.0, 0.0)),
        chord_direction=None if cfg.get("chord_direction") is None else tuple(cfg["chord_direction"]),
        rotary_inertia=cfg["rotary_inertia"],
    )


def added_mass_per_element(
    simulation_settings: Dict[str, Any], n_elements: int
) -> Optional[List[AddedMass]]:
    """One ``AddedMass`` per element from the ``[AddedMass]`` settings, or None when off.

    ``chord`` is one value or ``(n_elements,)``; ``midchord`` and
    ``chord_direction`` are one ``(X, Y)`` pair or ``(n_elements, 2)``, in B
    section components (module notes). ``rho_fluid``, ``model``,
    ``heave_local_axis`` and ``rotary_inertia`` are shared.
    """
    cfg = _settings(simulation_settings)
    if cfg is None:
        return None
    n = int(n_elements)
    chord = _per_element(cfg["chord"], n, 0, "chord")
    mid = cfg.get("midchord")
    mid = np.zeros((n, 2)) if mid is None else _per_element(mid, n, 2, "midchord")
    tdir = cfg.get("chord_direction")
    tdir = None if tdir is None else _per_element(tdir, n, 2, "chord_direction")
    axis = str(cfg.get("heave_local_axis") or "z")
    return [
        AddedMass(
            rho_fluid=float(cfg["rho_fluid"]),
            chord=float(chord[i]),
            heave_local_axis=axis,
            model=cfg["model"],
            midchord=(float(mid[i, 0]), float(mid[i, 1])),
            chord_direction=None if tdir is None else (float(tdir[i, 0]), float(tdir[i, 1])),
            rotary_inertia=cfg["rotary_inertia"],
        )
        for i in range(n)
    ]
