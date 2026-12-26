# onedfem/sections.py
"""The section provider: where 1d-fem gets its cross-section analyses.

1d-fem's beam elements need a section stiffness, and its pre- and post-processing need
wall laminates, section geometry, 2D section meshes, ply stress recovery and failure
criteria. None of that lives here. It comes from a **section provider**: a Python
package with the layout below. anisotropic-section-model is the default provider and
plugs in as it is; another package with the same modules and names can replace it::

    from onedfem.sections import set_section_provider
    set_section_provider("my_sections")        # a package name, or the module itself

The provider is imported the first time 1d-fem needs a section, so 1d-fem imports no
section package itself (``tests/test_import_boundary.py``). Install the default with
``pip install "onedfem[sections]"``.

Axes and order
--------------
A provider hands out its sections in the geometry kernel's blade frame B (contract 3.0,
``SectionAnalysis.frame == "B"``): beam axis Z, strains ``[gamma_X, gamma_Y, eps, kappa_X,
kappa_Y, kappa_Z]`` and forces ``[F_X, F_Y, N, M_X, M_Y, M_Z]``. 1d-fem's beam axes are
B reflected: beam axis ``x = Z``, section axes ``(y, z) = (Y, X)``, strains ``[eps, kappa_y,
kappa_z, gamma_xy, gamma_xz, phi]`` and forces ``[N, M_y, M_z, V_y, V_z, T]``, right-handed
(``frame == "engine"``). ``from_provider`` and ``to_provider`` convert every field, each by
a signed permutation (``B_FROM_BEAM`` on the strains and forces), so the round trip is exact.
1d-fem converts a section once, where it reads it; the provider's station modifiers
(``with_pretwist``, ``with_taper``) and its GBT alignment take sections in B.
``docs/u/U10_section_stiffness_order.md`` gives the reordering to BeamDyn.

Element signs
-------------
1d-fem's beam ``B`` matrices have ``kappa_y = -theta_y'``, so its elements read each
section with the sign of ``kappa_y`` flipped (``ELEMENT_SIGN``). That is 1d-fem's choice,
not the section's, so it is applied here and nowhere else: ``to_element_section`` converts a
provider's section to the beam axes and re-signs every signed field once, when an element
takes it, and marks the copy ``frame == "element"``. ``section_job`` applies tapers and
aligns GBT bases before any element sees a section, and ``element_pretwist`` goes back to B
around ``with_pretwist`` (both maps are exact).

Contract version
----------------
``SECTION_API`` is the version of the section contract this 1d-fem needs, ``(major,
minor)``. A provider declares the version it meets as ``SECTION_API_VERSION`` (package
level; anisotropic-section-model from 0.5.0). The first time a provider is used its major
number must match and its minor must be at least ``SECTION_API[1]``, or
``SectionProviderError`` is raised; a provider that declares no version is taken as 1.0
with a warning. The contract itself, and the split between the two packages, are in
anisotropic-section-model's ``docs/d/D10_package_boundary.md``.

What a provider must have
-------------------------
``PROVIDER_MODULES`` lists the modules and the names 1d-fem takes from each. A
provider's objects are used as anisotropic-section-model documents them (for example a
thin-walled analysis has ``stiffness``, ``shear_centre``, ``wall_strains_at`` ...).
``check_section_provider`` reports anything missing.
"""

from __future__ import annotations

import dataclasses
import importlib
import warnings
import weakref
from types import ModuleType
from typing import Dict, List, Optional, Tuple, Union

import numpy as np

#: the package used when no other provider is set
DEFAULT_SECTION_PROVIDER = "anisotropic_section_model"

#: the section-provider contract this 1d-fem needs: (major, minor)
SECTION_API = (3, 21)

#: 1d-fem's element sign on the right-handed strains (``kappa_y = -theta_y'``)
ELEMENT_SIGN = np.diag([1.0, -1.0, 1.0, 1.0, 1.0, 1.0])
#: ``SectionAnalysis.frame`` of a provider's section, and of 1d-fem's re-signed copy
ENGINE_FRAME, ELEMENT_FRAME = "engine", "element"

#: module (relative to the provider) -> names 1d-fem uses from it
PROVIDER_MODULES: Dict[str, Tuple[str, ...]] = {
    "section_analysis": ("SectionAnalysis",),
    "axes": ("from_swapped",),
    "ply_failure": ("CRITERIA", "DEFAULT_GRADIENT_CRITERIA", "GRADIENT_CRITERIA", "material_strength", "exposures",
                    "ply_stress_from_wall"),
    "section_strength": ("SectionStrength",),
    "gbt_alignment": ("align_gbt_pair", "gbt_signature", "mass_transform"),
    "thin_walled.laminate": ("DEFAULT_SHEAR_CORRECTION", "WallLaminate", "card_from_constants", "make_ply"),
    "thin_walled.thin_walled_geometry": ("MidlineGeometry", "MidlineWall"),
    "thin_walled.section_analysis": ("ThinWalledSectionAnalysis", "T_RATE"),
    "thin_walled.cross_section_modes": ("CrossSectionModes",),
    "thin_walled.stress_recovery": ("KeptField", "SaintVenantRecovery", "WallPointStress", "wall_point_stress"),
    "thin_walled.taper": ("SectionTaper", "section_taper_from_geometry"),
    "thin_walled.hygrothermal": ("LinearSectionField",),
    "thin_walled.from_geometry": ("thin_walled_from_cut",),
    "thin_walled.matched_walls": ("matched_sections",),
    "thin_walled.layup_sensitivity": ("LayupParameter", "gbt_section_derivative", "section_analysis_derivative",
                                    "section_derivative"),
    "solid.material": ("SolidMaterial", "HygrothermalProperties"),
    "solid.mesh": ("SectionMesh", "parse_section_mesh_2d"),
    "solid.section_loads": ("SectionLoad",),
    "solid.from_kernel": ("kernel_layer_split",),
    "solid.elements": ("quadrature", "shape"),
    "solid.section_analysis": ("SolidSectionAnalysis",),
    "solid.from_geometry": ("section_mesh_from_cut", "write_section_mesh_2d"),
    "solid.layup_sensitivity": ("solid_section_derivative",),
    "solid.taper": ("solid_section_taper",),
}

_provider: Optional[Union[str, ModuleType]] = None
_checked: "weakref.WeakSet[ModuleType]" = weakref.WeakSet()


class SectionProviderError(ImportError):
    """No section provider is installed, or it lacks a module 1d-fem needs."""


def set_section_provider(provider: Union[str, ModuleType, None]) -> None:
    """Use ``provider`` (a package name or module) for sections; ``None`` restores the default."""
    global _provider
    _provider = provider


def check_api_version(module: ModuleType) -> Tuple[int, int]:
    """The contract version ``module`` declares, checked against ``SECTION_API``.

    Raises ``SectionProviderError`` when the major numbers differ or the provider's minor is
    older than the one needed; warns (once) and returns ``(1, 0)`` when it declares none.
    """
    v = getattr(module, "SECTION_API_VERSION", None)
    if v is None:
        if module not in _checked:
            warnings.warn(f"section provider '{module.__name__}' declares no SECTION_API_VERSION; "
                          f"taking it as contract 1.0", stacklevel=3)
        _checked.add(module)
        return (1, 0)
    major, minor = int(v[0]), int(v[1])
    if major != SECTION_API[0] or minor < SECTION_API[1]:
        raise SectionProviderError(
            f"section provider '{module.__name__}' meets section contract {major}.{minor}; this 1d-fem needs "
            f"{SECTION_API[0]}.x with x >= {SECTION_API[1]} (see onedfem.sections, SECTION_API)")
    _checked.add(module)
    return (major, minor)


def section_provider() -> ModuleType:
    """The section provider package, imported on first use and checked against ``SECTION_API``."""
    global _provider
    p = DEFAULT_SECTION_PROVIDER if _provider is None else _provider
    if isinstance(p, ModuleType):
        if p not in _checked:
            check_api_version(p)
        return p
    try:
        module = importlib.import_module(p)
    except ImportError as exc:
        hint = ' (pip install "onedfem[sections]")' if p == DEFAULT_SECTION_PROVIDER else ""
        raise SectionProviderError(f"1d-fem needs a section provider for cross-sections; '{p}' could not be "
                                   f"imported{hint}: {exc}") from exc
    check_api_version(module)
    _provider = module
    return module


def section_module(name: str) -> ModuleType:
    """The provider's module ``name`` (for example ``"thin_walled.laminate"``)."""
    root = section_provider()
    try:
        return importlib.import_module(f"{root.__name__}.{name}")
    except ImportError as exc:
        raise SectionProviderError(f"section provider '{root.__name__}' has no module '{name}': {exc}") from exc


def section_import(name: str, *names: str):
    """``from <provider>.<name> import <names>``: the objects, in order (one object for one name)."""
    module = section_module(name)
    out = []
    for n in names:
        try:
            out.append(getattr(module, n))
        except AttributeError as exc:
            raise SectionProviderError(f"section provider module '{module.__name__}' has no '{n}'") from exc
    return out[0] if len(out) == 1 else tuple(out)


def check_section_provider(provider: Union[str, ModuleType, None] = None) -> List[str]:
    """Modules and names of ``PROVIDER_MODULES`` that ``provider`` (default: the current one) lacks."""
    previous = _provider
    if provider is not None:
        set_section_provider(provider)
    missing: List[str] = []
    try:
        for name, names in PROVIDER_MODULES.items():
            try:
                module = section_module(name)
            except SectionProviderError:
                missing.append(name)
                continue
            missing += [f"{name}.{n}" for n in names if not hasattr(module, n)]
    finally:
        if provider is not None:
            set_section_provider(previous)
    return missing


# ---------------------------------------------------------------------- provider frame
# A provider hands out its sections in the blade frame B (contract 3.0): beam axis Z, strains
# [gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]. 1d-fem's beam axes are B reflected
# (x = Z, y = Y, z = X), so each map below is a signed permutation and the conversion is exact.
def _signed(rows) -> np.ndarray:
    """``rows[i] = (j, s)``: entry ``i`` of the result is ``s`` times entry ``j``."""
    Q = np.zeros((len(rows), len(rows)))
    for i, (j, s) in enumerate(rows):
        Q[i, j] = s
    return Q


def _blockdiag(A: np.ndarray, n: int) -> np.ndarray:
    """``A`` and an ``n x n`` identity on the diagonal."""
    k = A.shape[0]
    out = np.eye(k + n)
    out[:k, :k] = A
    return out


#: strains and forces, B from 1d-fem's beam axes: [gX, gY, eps, kX, kY, kZ] = [g_xz, g_xy, eps, -k_z, -k_y, -phi]
B_FROM_BEAM = _signed([(4, 1), (3, 1), (0, 1), (2, -1), (1, -1), (5, -1)])
_T4 = _signed([(0, 1), (2, -1), (1, -1), (3, -1)])                     # classical [eps, kX, kY, kZ]
_D6 = _signed([(2, 1), (1, 1), (0, 1), (5, -1), (4, -1), (3, -1)])     # displacements and rotations
_W2 = -np.eye(2)                                                       # Benscoter [d, psi']
_C2 = _signed([(1, 1), (0, 1)])                                        # third-order [chi_X, chi_Y]
_G7 = _signed([(0, 1), (2, 1), (1, 1), (3, 1), (5, 1), (4, 1), (6, 1)])  # second-order rows
_Q3 = _signed([(1, 1), (0, 1), (2, -1)])                               # GBT in-plane [u_X, u_Y, th_Z]
_K2 = _signed([(1, -1), (0, -1)])                                      # Brazier (kappa_X, kappa_Y)
#: B keys of a provider's mass, section-constant and mass-derivative dictionaries -> 1d-fem's
_KEYS_FROM_B = {"X_m": "z_m", "Y_m": "y_m", "I_XX": "I_zz", "I_YY": "I_yy", "I_XY": "I_yz",
                "mX": "mz", "mY": "my", "XX": "zz", "YY": "yy", "XY": "yz"}
_CONSTANTS_FROM_B = {"I_XX": "I_z", "I_YY": "I_y"}
B_FRAME = "B"


def _mat(A, L: np.ndarray, R: Optional[np.ndarray] = None, to_b: bool = False):
    """``L^T A R`` (beam axes from B) or ``L A R^T`` (B from beam axes); ``None`` stays ``None``."""
    if A is None:
        return None
    R = L if R is None else R
    A = np.asarray(A, dtype=np.float64)
    return L @ A @ R.T if to_b else L.T @ A @ R


def _with(X: np.ndarray) -> np.ndarray:
    """``B_FROM_BEAM`` and ``X`` (two extra strains) on the diagonal."""
    out = np.zeros((8, 8))
    out[:6, :6], out[6:, 6:] = B_FROM_BEAM, X
    return out


def _gbt(n: int) -> np.ndarray:
    return _blockdiag(B_FROM_BEAM, n - 6)


def _gbt_geometric(G, to_b: bool):
    if G is None:
        return None
    Q = _blockdiag(_Q3, G[0].shape[0] - 3)
    T = _gbt(G[0].shape[2])
    Q, T = (Q, T) if to_b else (Q.T, T.T)
    return tuple(np.einsum("ai,bj,ije,fe->abf", Q, Q, np.asarray(X, dtype=np.float64), T) for X in G)


def _gbt_brazier(Bz, to_b: bool):
    if Bz is None:
        return None
    Tb, Qb = (np.asarray(x, dtype=np.float64) for x in Bz)
    K2, T = (_K2, _gbt(Tb.shape[2])) if to_b else (_K2.T, _gbt(Tb.shape[2]).T)
    return np.einsum("ab,mbe,fe->maf", K2, Tb, T), np.einsum("ab,mnbc,dc->mnad", K2, Qb, K2)


def _points(P, n: int):
    return None if P is None else np.asarray(P, dtype=np.float64)[:, [1, 0, 2][:n]]


def _centre(c):
    return None if c is None else (float(c[1]), float(c[0]))


#: field -> its map ``(value, to_b) -> value``, for sections and section derivatives
_FIELDS = {
    "stiffness": lambda A, b: _mat(A, B_FROM_BEAM, to_b=b),
    "flexibility": lambda A, b: _mat(A, B_FROM_BEAM, to_b=b),
    "classical_stiffness": lambda A, b: _mat(A, _T4, to_b=b),
    "shear_centre": lambda c, b: _centre(c),
    "tension_centre": lambda c, b: _centre(c),
    "mass_matrix": lambda A, b: _mat(A, _D6, to_b=b),
    "benscoter_stiffness": lambda A, b: _mat(A, _with(_W2), to_b=b),
    "third_order_stiffness": lambda A, b: _mat(A, _with(_C2), to_b=b),
    "third_order_rate": lambda A, b: _mat(A, _C2, B_FROM_BEAM, to_b=b),
    "geometric_terms": lambda A, b: _mat(A, _G7, B_FROM_BEAM, to_b=b),
    "benscoter_geometric_terms": lambda A, b: _mat(A, _G7, _W2, to_b=b),
    "third_order_geometric_terms": lambda A, b: _mat(A, _G7, _C2, to_b=b),
    "axial_points": lambda P, b: _points(P, 3),
    "axial_positions": lambda P, b: _points(P, 2),
    "gbt_stiffness": lambda A, b: None if A is None else _mat(A, _gbt(np.shape(A)[0]), to_b=b),
    "gbt_mass": lambda A, b: None if A is None else _mat(A, _blockdiag(_D6, np.shape(A)[0] - 6), to_b=b),
    "gbt_geometric": _gbt_geometric,
    "gbt_brazier": _gbt_brazier,
    "beam_strains": lambda P, b: None if P is None else tuple(_mat(x, B_FROM_BEAM, to_b=b) for x in P),
    "warping_fields": lambda W, b: None if W is None else tuple(
        _mat(x, np.eye(np.shape(x)[0]), B_FROM_BEAM, to_b=b) for x in W),
    # contract 3.5: amplitudes of a basis of section fields; the first six are displacements
    # and rotations (D6), the others scalars. Displacements carry no element sign.
    # The force index of its per-force geometric stiffness (contract 3.16) maps as the forces.
    "mode_basis": lambda mb, b: None if mb is None else mb.mapped(
        _D6 if b else _D6.T, B_FRAME if b else ENGINE_FRAME,
        **({} if getattr(mb, "geometric", None) is None else {"force_map": B_FROM_BEAM if b else B_FROM_BEAM.T})),
}


def _keys(d, table: Dict[str, str], to_b: bool):
    if d is None:
        return None
    m = {v: k for k, v in table.items()} if to_b else table
    return {m.get(k, k): v for k, v in dict(d).items()}


def _convert(obj, to_b: bool):
    """A provider dataclass (section or section derivative) between B and the beam axes."""
    names = {f.name for f in dataclasses.fields(obj)}
    kw = {k: fn(getattr(obj, k), to_b) for k, fn in _FIELDS.items() if k in names}
    if "mass" in names:
        kw["mass"] = _keys(obj.mass, _KEYS_FROM_B, to_b)
    if "section_constants" in names:
        kw["section_constants"] = _keys(obj.section_constants, _CONSTANTS_FROM_B, to_b)
    kw["frame"] = B_FRAME if to_b else ENGINE_FRAME
    return dataclasses.replace(obj, **kw)


def from_provider(obj):
    """A provider's section (or ``section_analysis_derivative``) in 1d-fem's beam axes,
    ``frame == "engine"``. ``None``, and an object already in the beam axes, are returned as
    they are."""
    if obj is None or getattr(obj, "frame", B_FRAME) != B_FRAME:
        return obj
    return _convert(obj, False)


def to_provider(obj):
    """Inverse of ``from_provider`` (an element-frame section is first re-signed back)."""
    if obj is None:
        return None
    frame = getattr(obj, "frame", B_FRAME)
    if frame == B_FRAME:
        return obj
    if frame == ELEMENT_FRAME:
        obj = _resign(obj, ENGINE_FRAME)
    return _convert(obj, True)


# ---------------------------------------------------------------------- element signs
def _resign(sa, frame: str):
    """``sa`` with the sign of ``kappa_y`` flipped in every signed field, marked ``frame``."""
    s6 = np.diag(ELEMENT_SIGN).copy()
    s4 = s6[[0, 1, 2, 5]]
    s8 = np.r_[s6, 1.0, 1.0]

    def sym(A, s):
        return None if A is None else s[:, None] * np.asarray(A, dtype=np.float64) * s[None, :]

    kw = {
        "stiffness": sym(sa.stiffness, s6),
        "classical_stiffness": sym(sa.classical_stiffness, s4),
        "frame": frame,
    }
    for name in ("benscoter_stiffness", "third_order_stiffness"):
        kw[name] = sym(getattr(sa, name, None), s8)
    for name in ("third_order_rate", "geometric_terms"):          # columns: the six strains or forces
        A = getattr(sa, name, None)
        kw[name] = None if A is None else np.asarray(A, dtype=np.float64) * s6[None, :]
    Kg = getattr(sa, "gbt_stiffness", None)
    if Kg is not None:
        sg = np.ones(Kg.shape[0])
        sg[1] = -1.0
        kw["gbt_stiffness"] = sym(Kg, sg)
        G = getattr(sa, "gbt_geometric", None)
        kw["gbt_geometric"] = None if G is None else tuple(np.asarray(T, dtype=np.float64) * sg for T in G)
        Bz = getattr(sa, "gbt_brazier", None)
        if Bz is not None:
            sk = np.array([-1.0, 1.0])       # signs of (kappa_y, kappa_z)
            Tb, Qb = Bz
            kw["gbt_brazier"] = (np.asarray(Tb) * sk[None, :, None] * sg[None, None, :],
                                 np.asarray(Qb) * np.outer(sk, sk)[None, None])
    return dataclasses.replace(sa, **kw)


_element_copies: "Dict[int, Tuple[weakref.ref, object]]" = {}


def to_element_section(sa):
    """The provider's section ``sa`` as 1d-fem's elements read it: from frame B to the beam axes
    (``from_provider``), then ``ELEMENT_SIGN`` applied.

    A section already in the element frame is returned as it is; ``None`` stays ``None``.
    One copy is made per provider section, so elements sharing a section share its copy.
    """
    if sa is None or getattr(sa, "frame", B_FRAME) == ELEMENT_FRAME:
        return sa
    key = id(sa)
    hit = _element_copies.get(key)
    if hit is not None and hit[0]() is sa:
        return hit[1]
    out = _resign(from_provider(sa), ELEMENT_FRAME)
    try:
        ref = weakref.ref(sa, lambda _r, k=key: _element_copies.pop(k, None))
    except TypeError:                     # not weak-referenceable: no sharing
        return out
    _element_copies[key] = (ref, out)
    return out


def to_engine_section(sa):
    """An element's section in 1d-fem's beam axes, unsigned (``frame == "engine"``)."""
    if sa is None:
        return None
    frame = getattr(sa, "frame", B_FRAME)
    if frame == ELEMENT_FRAME:
        return _resign(sa, ENGINE_FRAME)
    return from_provider(sa)


def element_pretwist(sa, rate: float):
    """``with_pretwist`` of a section at ``rate`` (rad/m about 1d-fem's beam axis x), in the
    section's own frame.

    The provider's ``with_pretwist`` takes a section in B and a rate about +Z, which is
    ``-rate``; the round trip through B is exact."""
    if not rate:
        return sa
    frame = getattr(sa, "frame", B_FRAME)
    out = to_provider(sa).with_pretwist(-rate)
    if frame == ELEMENT_FRAME:
        return _resign(from_provider(out), ELEMENT_FRAME)
    return out if frame == B_FRAME else from_provider(out)


def element_curvature(sa, k_y: float, k_z: float):
    """The Winkler-Bach correction of a section on a beam curved at ``(k_y, k_z)`` (1/m,
    element axes), in the section's own frame.

    The provider's ``SectionAnalysis.with_curvature`` (contract 3.7) does the section integral
    in B, with ``(k_X, k_Y) = (-k_z, k_y)``; the round trip through B is exact. A provider
    older than 3.7 has no such method, and the correction is then done here, on the same
    points and with the same numbers (``section_curvature``); that path goes when the pins
    reach contract 3.7.
    """
    if not k_y and not k_z:
        return sa
    frame = getattr(sa, "frame", B_FRAME)
    provider = to_provider(sa)
    if not hasattr(provider, "with_curvature"):
        el = sa if frame == ELEMENT_FRAME else _resign(from_provider(sa), ELEMENT_FRAME)
        out_el = _winkler(el, k_y, k_z)
        if frame == ELEMENT_FRAME:
            return out_el
        return to_provider(out_el) if frame == B_FRAME else _resign(out_el, ENGINE_FRAME)
    out = provider.with_curvature(-float(k_z), float(k_y))
    if frame == ELEMENT_FRAME:
        return _resign(from_provider(out), ELEMENT_FRAME)
    return out if frame == B_FRAME else from_provider(out)


# --- the Winkler integral for a provider older than contract 3.7 (goes with the pin bump) ---

def _winkler(section, k_y: float, k_z: float):
    """``section`` (element frame) on a beam curved at ``(k_y, k_z)`` (1/m, element axes).

    The axial and bending block of every stiffness (the 6 × 6, classical, Benscoter,
    third-order and GBT ones) gains::

        D[i, j] += ∫ E a_i a_j (1/g - 1) dA,    a = (1, -z, -y),
        g = 1 - z k_y - y k_z,    i, j in (eps_x, kappa_y, kappa_z)

    This is the Winkler-Bach curved beam. To first order it couples extension and
    bending by ``-k EI`` and is otherwise a ``(k h)²`` change. The integrals use the
    section's ``axial_points``. An isotropic ``section.txt`` rectangle is stored on
    3 × 3 points (exact for the pretwist polynomials); those are rebuilt here on
    5 × 5 points, which is what ``1/g`` needs. Shear, torsion, warping and mass are
    not corrected. A curvature that puts the centre of curvature inside the section
    is refused. Zero curvature returns ``section`` itself.
    """
    if not k_y and not k_z:
        return section
    points = _winkler_points(section)
    y, z, wE = np.asarray(points, dtype=np.float64).T
    g = 1.0 - z * float(k_y) - y * float(k_z)
    if np.any(g <= 0.0):
        raise ValueError(
            f"curvature ({k_y:g}, {k_z:g}) 1/m puts the centre of curvature inside "
            "the section (1 - z k_y - y k_z <= 0 at a section point)"
        )
    a = np.stack([np.ones_like(y), -z, -y])
    dD = (a * (wE * (1.0 / g - 1.0))) @ a.T
    dD = 0.5 * (dD + dD.T)

    def add(K):
        if K is None:
            return None
        K = np.array(K, dtype=np.float64, copy=True)
        K[:3, :3] += dD
        return K

    return dataclasses.replace(
        section,
        stiffness=add(section.stiffness),
        classical_stiffness=add(section.classical_stiffness),
        benscoter_stiffness=add(section.benscoter_stiffness),
        third_order_stiffness=add(section.third_order_stiffness),
        gbt_stiffness=add(section.gbt_stiffness),
    )


def _winkler_points(section) -> np.ndarray:
    pts = section.axial_points
    if pts is None:
        raise ValueError(
            "the curvature correction needs the section's axial_points "
            "(a section with area and inertias)"
        )
    pts = np.asarray(pts, dtype=np.float64)
    if getattr(section, "source", None) == "isotropic" and pts.shape == (9, 3):
        return _winkler_rectangle_5x5(pts)
    return pts


def _winkler_rectangle_5x5(points: np.ndarray) -> np.ndarray:
    """5 × 5 Gauss points of the uniform rectangle implied by a 3 × 3 set.

    The weights are ``E dA``. The 3 × 3 rule is exact for ``∫ y²``, ``∫ z²`` and
    ``∫ 1``, so the extents and ``EA`` recovered here are the rectangle's own.
    """
    y, z, w = points.T
    wsum = float(w.sum())
    if wsum == 0.0:
        return points
    b = float(np.sqrt(max(12.0 * float(w @ (y * y)) / wsum, 0.0)))
    h = float(np.sqrt(max(12.0 * float(w @ (z * z)) / wsum, 0.0)))
    if b == 0.0 or h == 0.0:
        return points
    xi, gw = np.polynomial.legendre.leggauss(5)
    return np.array(
        [[0.5 * b * yi, 0.5 * h * zi, wsum * 0.25 * wy * wz]
         for yi, wy in zip(xi, gw) for zi, wz in zip(xi, gw)]
    )


#: sections solved on a curved, twisted beam, by (mesh, rates in B, taper, section id)
_solved: dict = {}


def element_solved_section(solid, rate: float, k_y: float, k_z: float, taper=None, section_id=None):
    """A 2D section solved again on the element's curved, twisted beam, in the element frame.

    ``solid`` is the provider's ``SolidSectionAnalysis`` of the straight section, ``rate`` the
    pretwist rate about 1d-fem's beam axis ``x`` and ``(k_y, k_z)`` the curvatures in element
    axes (``element_curvature``'s). The provider solves the section with
    ``initial_curvature`` in B (contract 3.3): the element axes are the engine's with
    ``kappa_y`` re-signed, and the engine is a reflection of B, so
    ``(k_X, k_Y, k_Z) = (-k_z, k_y, -rate)``. Unlike the modifiers it replaces
    (``with_pretwist`` and the Winkler correction) the warping is solved for the rates, and
    shear, torsion and mass are corrected too. ``taper`` (the element's ``SectionTaper``) is
    applied again. Sections are shared between elements with the same mesh and rates.
    """
    rates = (-float(k_z), float(k_y), -float(rate))
    key = (id(solid.mesh), rates, id(taper), section_id)
    hit = _solved.get(key)
    if hit is not None and hit[0] is solid.mesh:
        return hit[1]
    SolidSectionAnalysis = section_import("solid.section_analysis", "SolidSectionAnalysis")
    SectionAnalysis = section_import("section_analysis", "SectionAnalysis")
    sa = SectionAnalysis.from_solid(SolidSectionAnalysis(solid.mesh, initial_curvature=rates), section_id)
    if taper is not None:
        sa = sa.with_taper(taper)
    out = to_element_section(sa)
    _solved[key] = (solid.mesh, out)
    return out


__all__ = [
    "B_FRAME",
    "B_FROM_BEAM",
    "DEFAULT_SECTION_PROVIDER",
    "ELEMENT_FRAME",
    "ELEMENT_SIGN",
    "ENGINE_FRAME",
    "PROVIDER_MODULES",
    "SECTION_API",
    "SectionProviderError",
    "check_api_version",
    "check_section_provider",
    "element_curvature",
    "element_pretwist",
    "element_solved_section",
    "from_provider",
    "section_import",
    "section_module",
    "section_provider",
    "set_section_provider",
    "to_provider",
    "to_element_section",
    "to_engine_section",
]
