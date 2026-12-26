# pre_processing/element_library/hydrostatic.py
"""Weight and buoyancy of a beam in a uniform gravity field, as a static prestress for free vibration.

A beam at rest in a uniform gravity field ``g`` (a global vector, m/s**2) carries
two distributed dead loads per unit length:

- **weight** ``q_w = m' g``, at the section's mass points (``section_point_masses``,
  the same four points the rotating-frame terms use, so the mass centre and the
  section mass are the section provider's);
- **buoyancy** ``q_b = -rho_fluid A g``, at the centre of buoyancy, where ``A``
  is the area the section's outer surface displaces (walls and cavities not
  subtracted: a sealed section) and the centre of buoyancy is that area's
  centroid (Archimedes; the hydrostatic pressure on a closed body integrates to
  ``-rho_fluid V g`` through the centroid of ``V``).

The caller gives the buoyancy per unit length ``buoyancy_per_length`` (N/m, its
magnitude ``rho_fluid A |g|``). Giving ``rho_fluid`` with ``area`` instead is
deprecated and removed in 0.9.0.

Neither load changes the mass matrix. They change the frequencies through the
static state they cause: the effective axial force along a blade hanging down
or standing up (the weight in water is ``(m' - rho_fluid A) g``), and the load
stiffness of a dead force at an offset point.

Where the centre sits
    ``centre`` is the centre of buoyancy from the beam axis, ``(X, Y)`` in the
    blade frame B of the suite's geometry kernel (``X`` flapwise towards the
    suction side, ``Y`` edgewise towards the trailing edge), as the added-mass
    ``midchord`` (``added_mass``). 1d-fem reads it in the element's section axes,
    where B's ``(X, Y)`` is the element's ``(z, y)``.

Weak form
    A point at section offset ``r`` moves by ``u + theta x r + 1/2 theta x (theta x r)``
    (as ``rotating_frame``). A dead force ``f`` (per length) there gives the
    load vector ``f_s = sum Phi^T f`` and, from the second-order term, the load
    stiffness ``K_load = sum Theta^T [(f . r) I - 1/2 (f r^T + r f^T)] Theta``,
    summed over Gauss points (weight ``w``, Jacobian ``L/2``) and load points.
    The runner solves ``(K + K_load) U_s = f_s`` on the free DOFs and adds
    ``K_load + K_sigma(U_s)`` to the stiffness of the eigenproblem.

Limitations
    Straight elements (rotated and twisted allowed); a curved element raises.
    The external pressure's own follower terms on a deforming surface are not
    modelled: the buoyancy is a dead load at the undeformed centroid. Flooded
    sections are the caller's to describe (pass the displaced area of the
    solid material only).

The default is off: no ``hydrostatic`` block, or ``gravity`` unset, leaves the
eigenproblem unchanged.

Public API
----------
Hydrostatic, HydrostaticGaussPointData, HydrostaticObject, element_hydrostatic,
hydrostatic_per_element.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import numpy.typing as npt

from onedfem.pre_processing.element_library.beam_load_interpolation import beam_field_interpolation
from onedfem.pre_processing.element_library.element_frame import node_dof_rotation
from onedfem.pre_processing.element_library.rotating_frame import (
    _section_mass,
    _skew,
    _twist_rotation,
    section_point_masses,
)

__all__ = [
    "Hydrostatic",
    "HydrostaticGaussPointData",
    "HydrostaticObject",
    "element_hydrostatic",
    "hydrostatic_per_element",
]


def _vector3(value, name: str) -> Tuple[float, float, float]:
    a = np.asarray(value, dtype=np.float64).reshape(-1)
    if a.shape != (3,) or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be three finite numbers (global m/s**2); got {value!r}")
    return float(a[0]), float(a[1]), float(a[2])


def _pair(value, name: str) -> Tuple[float, float]:
    a = np.asarray(value, dtype=np.float64).reshape(-1)
    if a.shape != (2,) or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be two finite numbers (X, Y) in B; got {value!r}")
    return float(a[0]), float(a[1])


def _flag(value, name: str) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, str) and value.strip().lower() in ("true", "false"):
        return value.strip().lower() == "true"
    raise ValueError(f"{name} must be true or false, got {value!r}")


@dataclass(frozen=True)
class Hydrostatic:
    """Weight and buoyancy of one element's section in the gravity field ``gravity`` (global).

    ``weight`` puts the section's own weight on (default). ``buoyancy_per_length``
    (N/m, default 0: a beam in air) acts against ``gravity`` at ``centre``
    (``(X, Y)`` in B from the beam axis). ``rho_fluid`` with ``area`` is the
    deprecated way in, removed in 0.9.0: it sets ``buoyancy_per_length`` to
    ``rho_fluid * area * |g|``.
    """

    gravity: Tuple[float, float, float]
    weight: bool = True
    rho_fluid: float = 0.0
    area: float = 0.0
    centre: Tuple[float, float] = (0.0, 0.0)
    buoyancy_per_length: Optional[float] = None

    def __post_init__(self):
        object.__setattr__(self, "gravity", _vector3(self.gravity, "gravity"))
        object.__setattr__(self, "weight", _flag(self.weight, "weight"))
        object.__setattr__(self, "rho_fluid", float(self.rho_fluid))
        object.__setattr__(self, "area", float(self.area))
        if not np.isfinite(self.rho_fluid) or self.rho_fluid < 0.0:
            raise ValueError(f"rho_fluid must be >= 0, got {self.rho_fluid!r}")
        if not np.isfinite(self.area) or self.area < 0.0:
            raise ValueError(f"area must be >= 0, got {self.area!r}")
        object.__setattr__(self, "centre", _pair(self.centre, "centre"))
        g = float(np.linalg.norm(self.gravity))
        if self.rho_fluid > 0.0 or self.area > 0.0:
            if self.buoyancy_per_length is not None:
                raise ValueError("give buoyancy_per_length or rho_fluid and area, not both")
            warnings.warn(
                "buoyancy from rho_fluid and area is deprecated and will be removed in 0.9.0; "
                "give buoyancy_per_length", DeprecationWarning, stacklevel=3)
            object.__setattr__(self, "buoyancy_per_length", self.rho_fluid * self.area * g)
            return
        q = 0.0 if self.buoyancy_per_length is None else float(self.buoyancy_per_length)
        if not np.isfinite(q) or q < 0.0:
            raise ValueError(f"buoyancy_per_length must be finite and >= 0, got {self.buoyancy_per_length!r}")
        if q > 0.0 and g == 0.0:
            raise ValueError("buoyancy_per_length needs a gravity that is not zero, for its direction")
        object.__setattr__(self, "buoyancy_per_length", q)

    def _displaced_mass_per_length(self) -> float:
        """The buoyancy per unit gravity (kg/m)."""
        if self.rho_fluid > 0.0:
            return self.rho_fluid * self.area
        q = float(self.buoyancy_per_length or 0.0)
        return q / float(np.linalg.norm(self.gravity)) if q > 0.0 else 0.0

    def centre_local(self) -> npt.NDArray[np.float64]:
        """The centre of buoyancy in element section axes ``(x, y, z)``: B's ``(X, Y)`` is ``(z, y)``."""
        return np.array([0.0, self.centre[1], self.centre[0]])


@dataclass
class HydrostaticGaussPointData:
    """One Gauss station: load points ``offsets`` (k, 3, global, from the axis) and ``forces`` (k, 3) per length."""

    xi: float
    weight: float
    jacobian: float
    offsets: npt.NDArray[np.float64]
    forces: npt.NDArray[np.float64]
    Phi: npt.NDArray[np.float64]
    Theta: npt.NDArray[np.float64]


@dataclass
class HydrostaticObject:
    """Static load ``f_s`` (n,) and load stiffness ``K_load`` (n, n) of one element, global DOFs."""

    element_id: int
    model: Hydrostatic
    f_s: npt.NDArray[np.float64]
    K_load: npt.NDArray[np.float64]
    gauss_data: List[HydrostaticGaussPointData] = field(default_factory=list)


def element_hydrostatic(
    element,
    p0: npt.ArrayLike,
    p1: npt.ArrayLike,
    model: Hydrostatic,
    R0: Optional[np.ndarray] = None,
    R1: Optional[np.ndarray] = None,
    n_dof: Optional[int] = None,
    n_gauss: int = 4,
) -> HydrostaticObject:
    """Weight and buoyancy load and load stiffness of one straight element (module notes).

    Frames default to the element's own (``_frame_R0`` / ``_frame_R1``), else global
    axes. ``n_dof`` defaults to the element's DOF count; DOFs past the first 12
    carry no load.
    """
    if getattr(element, "_frame_arc", None) is not None:
        raise NotImplementedError(
            f"Element {element.element_id}: weight and buoyancy prestress is not available "
            "for curved elements"
        )
    kind = getattr(element, "bending_interpolation", None)
    if kind not in ("hermite", "linear"):
        raise NotImplementedError(
            f"Element {element.element_id}: weight and buoyancy prestress is a beam model; "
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
    g = np.asarray(model.gravity)

    # load points in section axes (x, y, z) and their force per length along g
    yz_pts, scale = [], []
    if model.weight:
        yz, mp = section_point_masses(_section_mass(element))
        for k in range(4):
            if mp[k] > 0.0:
                yz_pts.append(np.array([0.0, yz[k, 0], yz[k, 1]]))
                scale.append(float(mp[k]))
    displaced = model._displaced_mass_per_length()
    if displaced > 0.0:
        yz_pts.append(model.centre_local())
        scale.append(-displaced)
    local = np.array(yz_pts).reshape(-1, 3)
    forces = np.outer(np.asarray(scale, dtype=np.float64), g).reshape(-1, 3)

    f_s = np.zeros(n_dof)
    K_load = np.zeros((n_dof, n_dof))
    cache: List[HydrostaticGaussPointData] = []
    xg, wg = np.polynomial.legendre.leggauss(n_gauss)
    detJ = 0.5 * L
    for xi, w in zip(xg, wg):
        t = 0.5 * (1.0 + xi)
        Rs = Rt(t)
        N = beam_field_interpolation(xi, L, kind)
        F = np.zeros((6, n_dof))
        F[:, :12] = N
        F = np.vstack([R0 @ F[:3], R0 @ F[3:]]) @ T
        U_ax, Theta = F[:3], F[3:]
        offs = (Rs @ local.T).T
        Phi = np.stack([U_ax - _skew(r) @ Theta for r in offs]) if offs.size else np.zeros((0, 3, n_dof))
        for k in range(offs.shape[0]):
            r, f = offs[k], forces[k]
            f_s += w * detJ * Phi[k].T @ f
            Kt = (f @ r) * np.eye(3) - 0.5 * (np.outer(f, r) + np.outer(r, f))
            K_load += w * detJ * Theta.T @ Kt @ Theta
        cache.append(HydrostaticGaussPointData(
            xi=float(xi), weight=float(w), jacobian=detJ, offsets=offs, forces=forces.copy(),
            Phi=Phi, Theta=Theta))
    return HydrostaticObject(
        element_id=int(element.element_id), model=model, f_s=f_s,
        K_load=0.5 * (K_load + K_load.T), gauss_data=cache)


def _per_element(value, n: int, width: int, name: str) -> np.ndarray:
    a = np.asarray(value, dtype=np.float64)
    one = () if width == 0 else (width,)
    if a.shape == one:
        return np.broadcast_to(a, (n, *one)).copy()
    if a.shape == (n, *one):
        return a.copy()
    raise ValueError(
        f"[Hydrostatic] {name} must have shape {one or 'scalar'} or {(n, *one)} "
        f"(one per element); got {a.shape}"
    )


def hydrostatic_per_element(
    simulation_settings: Dict[str, Any], n_elements: int
) -> Optional[List[Hydrostatic]]:
    """One ``Hydrostatic`` per element from the ``hydrostatic`` settings, or None when off.

    Off when the block is absent or ``gravity`` is unset. ``gravity`` (global,
    m/s**2) and ``weight`` (default true) are shared; ``buoyancy_per_length``
    (N/m, default 0) is one value or ``(n_elements,)`` and ``centre`` one
    ``(X, Y)`` pair in B or ``(n_elements, 2)``. ``rho_fluid`` (shared) with
    ``area`` (one value or per element) is the deprecated input; one without the
    other is refused.
    """
    cfg = (simulation_settings or {}).get("hydrostatic") or {}
    if cfg.get("gravity") is None:
        for key in ("rho_fluid", "area", "buoyancy_per_length", "centre"):
            if cfg.get(key) is not None:
                raise ValueError(f"[Hydrostatic] {key} is set but gravity is not")
        return None
    n = int(n_elements)
    rho = cfg.get("rho_fluid")
    area = cfg.get("area")
    if (rho is None) != (area is None):
        raise ValueError("[Hydrostatic] buoyancy needs both rho_fluid and area")
    buoyancy = cfg.get("buoyancy_per_length")
    if area is not None and buoyancy is not None:
        raise ValueError("[Hydrostatic] give buoyancy_per_length or rho_fluid and area, not both")
    area = np.zeros(n) if area is None else _per_element(area, n, 0, "area")
    if buoyancy is not None:
        buoyancy = _per_element(buoyancy, n, 0, "buoyancy_per_length")
    centre = cfg.get("centre")
    centre = np.zeros((n, 2)) if centre is None else _per_element(centre, n, 2, "centre")
    weight = _flag(cfg.get("weight", True), "[Hydrostatic] weight")
    return [
        Hydrostatic(
            gravity=tuple(cfg["gravity"]),
            weight=weight,
            rho_fluid=0.0 if rho is None else float(rho),
            area=float(area[i]),
            centre=(float(centre[i, 0]), float(centre[i, 1])),
            buoyancy_per_length=None if buoyancy is None else float(buoyancy[i]),
        )
        for i in range(n)
    ]
