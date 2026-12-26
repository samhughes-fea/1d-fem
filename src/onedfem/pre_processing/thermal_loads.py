# pre_processing/thermal_loads.py
"""Temperature and moisture loads of beam elements on 2D sections (``thermal_load.txt``).

The section provider solves the free beam of a section under a field linear over its plane
(``SolidSectionAnalysis.hygrothermal``): the free strains ``psi_T``, for which the section
forces are ``F = K (psi - psi_T)``, and the residual stresses that stay in the section. An
element takes ``psi_T`` as an initial strain; an element on a mode basis takes the free beam's
warping too, as amplitudes of the basis (R24).

Public API
----------
THERMAL_KEY, ThermalLoad, thermal_loads_per_element, check_material_ids.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import cached_property
from typing import Any, Dict, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
import numpy.typing as npt

from onedfem.pre_processing.parsing.thermal_load_parser import THERMAL_LOAD_FILE
from onedfem.sections import section_import

THERMAL_KEY = "thermal_load_per_element"


@dataclass(frozen=True)
class ThermalLoad:
    """One element's temperature and moisture change.

    ``values`` (6,) are the row of ``[Thermal_Load]`` (``THERMAL_COMPONENTS``). ``response`` is
    the provider's free beam under it, with
    ``free_strains`` ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]`` right-handed about the
    section origin; the stress recovery adds its residual stresses.
    """

    values: Tuple[float, ...]
    response: Any = field(repr=False)

    @property
    def free_strains(self) -> npt.NDArray[np.float64]:
        """``psi_T`` (6,), element-signed (``kappa_y = -theta_y'``)."""
        psi = np.array(self.response.free_strains, dtype=np.float64)
        psi[1] = -psi[1]
        return psi

    @cached_property
    def residual_points(self) -> list:
        """``PointStress`` of the free beam at the section's quadrature points: the residual stresses."""
        return self.response.analysis.point_stresses(hygrothermal=self.response)

    @cached_property
    def residual_rate_load(self) -> npt.NDArray[np.float64]:
        """``int N^T [sigma_xx, tau_xy, tau_xz] dA`` of the residual stresses on the section's nodal
        vector (three per node): their work on the rate ``g'`` of a warping field ``g``."""
        mesh = self.response.analysis.mesh
        out = np.zeros((np.shape(mesh.nodes)[0], 3))
        for q, p in zip(mesh.quadrature_points(), self.residual_points):
            np.add.at(out, np.asarray(q.nodes), q.weight * np.outer(q.N, np.asarray(p.stress)[[0, 5, 4]]))
        return out.ravel()

    @cached_property
    def residual_interfaces(self) -> list:
        """The free beam's ``interface_stresses``."""
        return self.response.analysis.interface_stresses(hygrothermal=self.response)


def _field(v: npt.ArrayLike):
    LinearSectionField = section_import("thin_walled.hygrothermal", "LinearSectionField")
    T, Ty, Tz, C, Cy, Cz = (float(x) for x in np.asarray(v))
    return LinearSectionField(T, (Ty, Tz), C, (Cy, Cz))


def thermal_loads_per_element(ids: Sequence[int], loads: Mapping[int, np.ndarray], assignment: Mapping[int, int],
                              solid: Mapping[int, Any], type_of: Mapping[int, str], tapered: Set[int]
                              ) -> Tuple[Optional[ThermalLoad], ...]:
    """The ``ThermalLoad`` of every element in ``ids`` (``None`` without one). Each section is
    solved once per distinct load. Raises where the load cannot be applied."""
    from onedfem.pre_processing.element_library.element_factory import ElementFactory

    def refuse(elements: List[int], why: str) -> None:
        if elements:
            raise ValueError(f"{THERMAL_LOAD_FILE}: {why}: {sorted(elements)}")

    refuse([e for e in loads if e not in set(ids)], "unknown elements")
    refuse([e for e in loads if assignment.get(e) not in solid],
           "thermal and moisture loads need a section meshed in 2D (section_mesh_2d.txt, or a [Section_Mesh_2D] row "
           "for a section of section_geometry.txt); elements without one")
    takes = ElementFactory.types_with("supports_thermal_load")
    refuse([e for e in loads if type_of and type_of.get(e) not in takes],
           f"only {', '.join(takes)} take thermal and moisture loads; other elements")
    refuse([e for e in loads if e in tapered], "the free strains of a section with a taper are not available; elements")
    refuse([e for e in loads if not any(getattr(m, "hygrothermal", None) is not None
                                        for m in solid[assignment[e]].mesh.materials.values())],
           "[Material_Expansion] has no row for any material of the section of elements")
    solved: Dict[Tuple, ThermalLoad] = {}
    out: List[Optional[ThermalLoad]] = []
    for e in ids:
        v = loads.get(e)
        if v is None or not np.any(v):
            out.append(None)
            continue
        key = (assignment[e], *(float(x) for x in v))
        if key not in solved:
            solved[key] = ThermalLoad(key[1:], solid[assignment[e]].hygrothermal(_field(v)))
        out.append(solved[key])
    return tuple(out)


def check_material_ids(expansions: Mapping[int, Any], known: Set[int]) -> None:
    """Refuse ``[Material_Expansion]`` rows of materials the job does not have."""
    unknown = sorted(set(expansions) - known)
    if unknown:
        raise ValueError(f"{THERMAL_LOAD_FILE}: [Material_Expansion] names unknown materials {unknown}")
