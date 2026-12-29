# pre_processing/element_library/added_mass.py
"""Added mass in water as a labelled strip-heave model.

This is a potential-flow model, not a measured frequency in water. No still-water
frequency, hydrodynamic coefficient, or empirical factor is implied or fitted.

Labelled model
    ``strip_heave``: two-dimensional unbounded-fluid added mass of a flat plate
    (thin-airfoil heave), applied as a consistent mass on the section-normal
    (heave) translation only. Edgewise (chordwise) added mass of a thin plate is
    left at zero. Axial, torsion, and extra DOFs (warping, GBT) carry none.

Coefficients
    ``mass_per_length`` ``m_a'`` (kg/m) and, optionally, ``inertia_per_length``
    ``I_a'`` (kg m**2/m) are the caller's, one value or one per element. The suite's
    fluid-load tool computes them for a flat plate:
    ``m_a' = rho_fluid * pi * (chord / 2)**2`` and
    ``I_a' = rho_fluid * pi * (chord / 2)**4 / 8``.

Deprecated input, removed in 0.9.0
    ``rho_fluid`` with ``chord`` (and ``rotary_inertia``) computes the same two
    formulas here, with a ``DeprecationWarning``.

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

Rotary added inertia (``inertia_per_length``, zero by default)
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

Limit: thick sections
    The plate formulas leave the thickness ``t`` out. An elliptic section of the
    same chord has the same heave added mass, but its pitch added inertia is the
    plate's times ``(1 - (t / chord)**2)**2`` (Newman 1977, as above). The plate's
    ``I_a'`` is therefore 13 % too high at 24 % thickness and 42 % too high at
    40 %, and a round section has none. The computed twist frequencies in water
    are then too low. The edgewise added mass left out here is
    ``rho_fluid * pi * (t / 2)**2`` for the ellipse, ``(t / chord)**2`` of its
    heave added mass. ``inertia_per_length`` is used as given, without a
    correction for thickness.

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

import warnings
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

MATRIX_MODEL = "matrix"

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


GIVEN_FORMULA = "coefficients given by the caller"

GIVEN_SOURCE = "the caller's mass_per_length and inertia_per_length"


def _deprecated(what: str, instead: str, stacklevel: int) -> None:
    warnings.warn(
        f"{what} is deprecated and will be removed in 0.9.0; {instead}",
        DeprecationWarning, stacklevel=stacklevel + 1)


def _coefficient(value, name: str) -> float:
    number = float(value)
    if not np.isfinite(number) or number < 0.0:
        raise ValueError(f"{name} must be finite and >= 0, got {value!r}")
    return number


def strip_heave_added_mass_per_length(rho_fluid: float, chord: float) -> float:
    """Deprecated, removed in 0.9.0: compute the coefficient outside 1d-fem.

    Heave added mass per unit span of a 2-D flat plate of chord ``chord``.

    ``m_a' = rho_fluid * pi * (chord / 2)**2``. ``rho_fluid`` and ``chord`` are
    supplied by the caller; this function does not choose seawater density or a
    blade chord.
    """
    _deprecated("strip_heave_added_mass_per_length",
                "compute rho_fluid * pi * (chord/2)**2 yourself or with the suite's fluid-load tool", 2)
    return _plate_mass(rho_fluid, chord)


def _plate_mass(rho_fluid: float, chord: float) -> float:
    rho = float(rho_fluid)
    c = float(chord)
    if rho < 0.0:
        raise ValueError(f"rho_fluid must be >= 0, got {rho_fluid!r}")
    if c < 0.0:
        raise ValueError(f"chord must be >= 0, got {chord!r}")
    return rho * np.pi * (c / 2.0) ** 2


def strip_pitch_added_inertia_per_length(rho_fluid: float, chord: float) -> float:
    """Deprecated, removed in 0.9.0: compute the coefficient outside 1d-fem.

    Pitch added inertia per unit span of a 2-D flat plate about its mid-chord.

    ``I_a' = rho_fluid * pi * (chord / 2)**4 / 8`` (kg m**2 / m). ``rho_fluid``
    and ``chord`` are the caller's.
    """
    _deprecated("strip_pitch_added_inertia_per_length",
                "compute rho_fluid * pi * (chord/2)**4 / 8 yourself or with the suite's fluid-load tool", 2)
    return _plate_inertia(rho_fluid, chord)


def _plate_inertia(rho_fluid: float, chord: float) -> float:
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
    """Labelled strip-heave added mass of one section: its coefficients, and where the plate sits.

    ``mass_per_length`` (kg/m) and ``inertia_per_length`` (kg m**2/m, default 0,
    about the mid-chord) are the caller's coefficients. ``rho_fluid`` with
    ``chord`` is the deprecated way in, removed in 0.9.0: it sets
    ``mass_per_length`` to the Newman/Theodorsen plate formula and, with
    ``rotary_inertia``, ``inertia_per_length`` to the plate's pitch added inertia.

    ``midchord`` is the plate's mid-chord point from the beam axis and
    ``chord_direction`` its leading-to-trailing-edge direction, both ``(X, Y)``
    section-plane components in the blade frame B (module notes). The default
    ``midchord`` ``(0, 0)`` puts the plate on the beam axis. With
    ``chord_direction`` unset the heave direction is ``heave_local_axis``;
    with it set, the plate normal, and ``heave_local_axis`` is not used.
    """

    rho_fluid: Optional[float] = None
    chord: Optional[float] = None
    heave_local_axis: str = "z"
    model: str = STRIP_HEAVE_MODEL
    midchord: Tuple[float, float] = (0.0, 0.0)
    chord_direction: Optional[Tuple[float, float]] = None
    rotary_inertia: bool = False
    mass_per_length: Optional[float] = None
    inertia_per_length: Optional[float] = None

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
        object.__setattr__(self, "midchord", _section_pair(self.midchord, "midchord"))
        object.__setattr__(self, "rotary_inertia", _flag(self.rotary_inertia, "rotary_inertia"))
        if self.rho_fluid is None and self.chord is None:
            self._set_given_coefficients()
        else:
            self._set_plate_coefficients()
        if self.chord_direction is not None:
            t = np.asarray(_section_pair(self.chord_direction, "chord_direction"))
            norm = float(np.linalg.norm(t))
            if norm == 0.0:
                raise ValueError("chord_direction must not be zero")
            object.__setattr__(self, "chord_direction", (float(t[0] / norm), float(t[1] / norm)))

    def _set_given_coefficients(self) -> None:
        if self.mass_per_length is None:
            raise ValueError("added mass needs mass_per_length (kg/m); no coefficient is invented")
        if self.rotary_inertia:
            raise ValueError(
                "rotary_inertia goes with rho_fluid and chord; give inertia_per_length instead")
        inertia = 0.0 if self.inertia_per_length is None else self.inertia_per_length
        object.__setattr__(self, "mass_per_length", _coefficient(self.mass_per_length, "mass_per_length"))
        object.__setattr__(self, "inertia_per_length", _coefficient(inertia, "inertia_per_length"))

    def _set_plate_coefficients(self) -> None:
        if self.mass_per_length is not None or self.inertia_per_length is not None:
            raise ValueError(
                "give mass_per_length (and inertia_per_length) or rho_fluid and chord, not both")
        if self.rho_fluid is None or self.chord is None:
            raise ValueError("rho_fluid and chord go together; or give mass_per_length")
        _deprecated("added mass from rho_fluid and chord",
                    "give mass_per_length and inertia_per_length", 4)
        rho, chord = float(self.rho_fluid), float(self.chord)
        object.__setattr__(self, "rho_fluid", rho)
        object.__setattr__(self, "chord", chord)
        object.__setattr__(self, "mass_per_length", _plate_mass(rho, chord))
        object.__setattr__(self, "inertia_per_length",
                           _plate_inertia(rho, chord) if self.rotary_inertia else 0.0)

    def heave_and_offset_local(self) -> Tuple[np.ndarray, np.ndarray]:
        """The heave direction ``n`` and the mid-chord point ``r`` in element section axes ``(x, y, z)``.

        B's section components ``(X, Y)`` are the element's ``(z, y)``.
        """
        return _heave_and_offset_local(self.midchord, self.chord_direction, self.heave_local_axis)

    @property
    def formula(self) -> str:
        if self.chord is None:
            return GIVEN_FORMULA
        if self.rotary_inertia:
            return f"{STRIP_HEAVE_FORMULA}; pitch {STRIP_PITCH_FORMULA}"
        return STRIP_HEAVE_FORMULA

    @property
    def source(self) -> str:
        if self.chord is None:
            return GIVEN_SOURCE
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


def _edge_direction_local(chord_direction, heave_local_axis: str) -> np.ndarray:
    """The chord direction ``t`` in element section axes: B's ``(X, Y)`` is ``(z, y)``.

    With no ``chord_direction`` it is the section axis normal to the heave axis and the beam axis.
    """
    t = np.zeros(3)
    if chord_direction is None:
        t[2 if heave_local_axis == "y" else 1] = 1.0
        return t
    t[1], t[2] = chord_direction[1], chord_direction[0]
    return t


def _heave_and_offset_local(midchord, chord_direction, heave_local_axis: str) -> Tuple[np.ndarray, np.ndarray]:
    """Heave direction ``n`` and mid-chord point ``r`` in element section axes; B's ``(X, Y)`` is ``(z, y)``."""
    r = np.array([0.0, midchord[1], midchord[0]])
    if chord_direction is None:
        n = np.zeros(3)
        n[_heave_index(heave_local_axis)] = 1.0
        return n, r
    t = np.array([0.0, chord_direction[1], chord_direction[0]])
    return np.cross([1.0, 0.0, 0.0], t), r


def _twist_rotation(R0: np.ndarray, R1: np.ndarray):
    """``R(t)``, ``t`` in [0, 1]: ``R0`` turned about its ``x`` by ``t`` times the twist to ``R1``."""
    beta = float(np.arctan2(R0[:, 2] @ R1[:, 1], R0[:, 1] @ R1[:, 1]))

    def R(t: float) -> np.ndarray:
        c, s = np.cos(beta * t), np.sin(beta * t)
        return R0 @ np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])

    return R


class _ElementRows:
    """The heave and pitch rows of one straight element at any ``xi`` (module notes, weak form).

    Shared by the strip model, which reads them at Gauss points, and the span
    matrix model (``added_mass_matrix``), which reads them at the caller's stations.
    """

    def __init__(self, element, p0, p1, R0, R1, n_dof, what: str):
        if getattr(element, "_frame_arc", None) is not None:
            raise NotImplementedError(
                f"Element {element.element_id}: {what} is not available "
                "for curved elements"
            )
        kind = getattr(element, "bending_interpolation", None)
        if kind not in ("hermite", "linear"):
            raise NotImplementedError(
                f"Element {element.element_id}: {what} is a beam model; "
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
        self.kind = kind
        self.n_dof = int(n_dof)
        self.L = float(np.linalg.norm(p1 - p0))
        self.R0 = R0
        self.T = node_dof_rotation(R0, R1, self.n_dof)
        self.Rt = _twist_rotation(R0, R1)

    def rows(self, xi: float, n_loc: np.ndarray, r_loc: np.ndarray):
        """``(direction, offset, Phi_h, Phi_p)`` at ``xi``: heave axis and mid-chord point (global), and the two rows."""
        Rs = self.Rt(0.5 * (1.0 + xi))
        N = beam_field_interpolation(xi, self.L, self.kind)
        F = np.zeros((6, self.n_dof))
        F[:, :12] = N
        F = np.vstack([self.R0 @ F[:3], self.R0 @ F[3:]]) @ self.T
        direction = Rs @ n_loc
        offset = Rs @ r_loc
        Phi_h = direction @ F[:3] + np.cross(offset, direction) @ F[3:]
        Phi_p = Rs[:, 0] @ F[3:]
        return direction, offset, Phi_h, Phi_p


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
    op = _ElementRows(element, p0, p1, R0, R1, n_dof, what="strip-heave added mass")
    n_loc, r_loc = model.heave_and_offset_local()
    m_a = model.mass_per_length
    i_a = model.inertia_per_length
    assert m_a is not None and i_a is not None  # __post_init__ fills both

    M_a = np.zeros((op.n_dof, op.n_dof))
    cache: List[AddedMassGaussPointData] = []
    xg, wg = np.polynomial.legendre.leggauss(n_gauss)
    detJ = 0.5 * op.L
    for xi, w in zip(xg, wg):
        direction, offset, Phi_h, Phi_p = op.rows(xi, n_loc, r_loc)
        M_a += w * detJ * m_a * np.outer(Phi_h, Phi_h)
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
    mass = cfg.get("mass_per_length")
    inertia = cfg.get("inertia_per_length")
    label = STRIP_HEAVE_MODEL if model is None else str(model).strip().lower()
    edgewise = (cfg.get("edgewise_mass_per_length"), cfg.get("edgewise_span_m"))
    if any(v is not None for v in edgewise) and label != MATRIX_MODEL:
        raise ValueError(
            f"[AddedMass] edgewise_mass_per_length goes with model = {MATRIX_MODEL}, not with strips; "
            f"got model = {model!r}"
        )
    if all(v is None for v in (model, rho, chord, mass, inertia)):
        return None
    if label == MATRIX_MODEL:
        raise ValueError(
            f"[AddedMass] model = {MATRIX_MODEL} is a matrix over the span, not a coefficient per "
            "element; read it with added_mass_matrix_from_settings"
        )
    if label != STRIP_HEAVE_MODEL:
        raise ValueError(
            f"[AddedMass] model must be {STRIP_HEAVE_MODEL!r} (Newman/Theodorsen "
            f"strip heave); got {model!r}"
        )
    if mass is None and (rho is None or chord is None):
        raise ValueError(
            "[AddedMass] strip_heave needs mass_per_length, or the deprecated pair "
            f"rho_fluid and chord ({STRIP_HEAVE_FORMULA}); no coefficient is invented"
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

    Off when the block is absent, or when ``model`` and every coefficient are
    unset. ``model = strip_heave`` with ``mass_per_length`` turns it on;
    ``inertia_per_length`` (default 0), ``midchord`` and ``chord_direction`` (B
    section components, module notes) are optional. ``rho_fluid``, ``chord`` and
    ``rotary_inertia`` are the deprecated input. A setting given per element is refused here; use ``added_mass_per_element``.
    """
    cfg = _settings(simulation_settings)
    if cfg is None:
        return None
    for key, width in (("chord", 0), ("mass_per_length", 0), ("inertia_per_length", 0),
                       ("midchord", 2), ("chord_direction", 2)):
        value = cfg.get(key)
        if value is not None and np.ndim(value) > (0 if width == 0 else 1):
            raise ValueError(
                f"[AddedMass] {key} is given per element; read it with added_mass_per_element"
            )
    return AddedMass(
        rho_fluid=cfg.get("rho_fluid"),
        chord=cfg.get("chord"),
        mass_per_length=cfg.get("mass_per_length"),
        inertia_per_length=cfg.get("inertia_per_length"),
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

    ``mass_per_length`` and ``inertia_per_length`` (and the deprecated ``chord``)
    are one value or ``(n_elements,)``; ``midchord`` and ``chord_direction`` are
    one ``(X, Y)`` pair or ``(n_elements, 2)``, in B section components (module
    notes). ``model``, ``heave_local_axis`` and the deprecated ``rho_fluid`` and
    ``rotary_inertia`` are shared.
    """
    cfg = _settings(simulation_settings)
    if cfg is None:
        return None
    n = int(n_elements)
    scalars = {key: _per_element(cfg[key], n, 0, key)
               for key in ("chord", "mass_per_length", "inertia_per_length") if cfg.get(key) is not None}
    mid = cfg.get("midchord")
    mid = np.zeros((n, 2)) if mid is None else _per_element(mid, n, 2, "midchord")
    tdir = cfg.get("chord_direction")
    tdir = None if tdir is None else _per_element(tdir, n, 2, "chord_direction")
    axis = str(cfg.get("heave_local_axis") or "z")
    return [
        AddedMass(
            rho_fluid=cfg.get("rho_fluid"),
            heave_local_axis=axis,
            model=cfg["model"],
            midchord=(float(mid[i, 0]), float(mid[i, 1])),
            chord_direction=None if tdir is None else (float(tdir[i, 0]), float(tdir[i, 1])),
            rotary_inertia=cfg["rotary_inertia"],
            **{key: float(values[i]) for key, values in scalars.items()},
        )
        for i in range(n)
    ]
