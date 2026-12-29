"""Public blade-like sections for the 2D, thin-walled and CalculiX prism comparison.

Everything here is made up for the check: NACA 0024 and circular outlines of 1 m chord with
textbook ply constants. The geometry kernel cuts and meshes them.
"""

from __future__ import annotations

from typing import Dict, Optional, Tuple

import numpy as np
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import section_solid_mesh
from laminate_constitutive_model import Ply

from onedfem.interfaces.blade.solid_sections import section_mesh
from onedfem.interfaces.blade.thin_walled_sections import thin_walled_from_cut
from onedfem.pre_processing.parsing.region_laminate_parser import region_laminates

CHORD = 1.0
QUANTITIES = ("EA", "EI_flap", "EI_edge", "GJ")
GLASS = dict(E1=38.6e9, E2=8.27e9, G12=4.14e9, nu12=0.26, G13=4.14e9, G23=3.063e9, rho=1800.0)
CARBON = dict(E1=181e9, E2=10.3e9, G12=7.17e9, nu12=0.28, G13=7.17e9, G23=3.679e9, rho=1600.0)
FOAM_E = 1e9                    # a stiff foam: webs soft in shear make the end effects reach further
FOAM = dict(E1=FOAM_E, E2=FOAM_E, G12=FOAM_E / 2.6, nu12=0.3, G13=FOAM_E / 2.6, G23=FOAM_E / 2.6, rho=200.0)
ISO_E, ISO_NU = 70e9, 0.3
ISO = dict(E1=ISO_E, E2=ISO_E, G12=ISO_E / 2.6, nu12=ISO_NU, G13=ISO_E / 2.6, G23=ISO_E / 2.6, rho=2700.0)
TUBE_T, CAP_T, WEB_T = 0.02, 0.012, 0.004
#: outline, layout, skin thickness and 2D element size of each section
SECTIONS = {
    "tube": (Airfoil.ellipse(1.0), "0A-LC-0R", TUBE_T, 0.05),
    "spar": (Airfoil.naca4("0024"), "2D-F-LC-0R", 0.006, 0.08),
    "thick_skin": (Airfoil.naca4("0024"), "2D-F-LC-0R", 0.020, 0.08),
}


def _laminate(constants: Dict[str, float], angles, thickness: float) -> WallLaminate:
    card = card_from_constants(**constants)
    return WallLaminate([Ply(card, thickness / len(angles), float(a)) for a in angles])


def build(name: str, cap_scale: float = 1.0, element_size: Optional[float] = None,
          rows_per_ply: int = 1) -> Tuple[object, object]:
    """``(thin-walled geometry, 2D mesh)`` of a section, its cap stiffness times ``cap_scale``."""
    airfoil, layout, skin, size = SECTIONS[name]
    stations = [Station(z, CHORD, airfoil, pitch_axis=0.3) for z in (0.0, 2.0)]
    webs = {} if name == "tube" else {"web_positions": (0.18, 0.48)}
    cut = BladeGeometry(stations, layout, skin, CAP_T, WEB_T, pitch_axis=0.3, trailing_edge="pinch",
                        **webs).section_at(1.0)
    if name == "tube":
        by_kind = {"skin": _laminate(ISO, [0], skin)}
    else:
        cap = {k: v * (cap_scale if k[0] in "EG" else 1.0) for k, v in CARBON.items()}
        by_kind = {"skin": _laminate(GLASS, [45, -45], skin), "web": _laminate(FOAM, [0], WEB_T),
                   "cap": _laminate(cap, [0], CAP_T)}
    laminates = region_laminates(by_kind)
    return thin_walled_from_cut(cut, laminates), section_mesh(
        cut, laminates, section_solid_mesh, element_size=element_size or size, rows_per_ply=rows_per_ply)


#: the stress check: a flapwise shear of 10 kN five chords outboard and a torque, FORCES order
STRESS_FORCES = np.array([0.0, -50e3, 0.0, 0.0, 10e3, 5e3])
#: its 2D mesh: two rows per ply, which the interface stresses need, and elements of 20 mm
STRESS_MESH = {"element_size": 0.02, "rows_per_ply": 2}


def carbon_area_2d(mesh) -> float:
    """Area of the 2D mesh's cap elements."""
    from anisotropic_section_model.solid.elements import shape

    x, w = np.polynomial.legendre.leggauss(3)
    return float(sum(wp * wq * np.linalg.det(shape(kind, p, q)[1] @ mesh.nodes[conn])
                     for conn, kind, label in zip(mesh.elements, mesh.kinds, mesh.labels)
                     if label.startswith("spar_cap") for p, wp in zip(x, w) for q, wq in zip(x, w)))


def carbon_area_thin_walled(geometry) -> float:
    """Area of the thin-walled section's caps, which run between the web mid-lines."""
    ends = [geometry.section.endpoints(wall) for wall in geometry.section.walls
            if geometry.wall_names[wall.wall_id].startswith("spar_cap")]
    return float(CAP_T * sum(np.linalg.norm(np.subtract(b, a)) for a, b in ends))


def quantities(K6) -> Dict[str, float]:
    """EA, the two EI about the tension centre and GJ, from a 6 x 6 with the shear forces free."""
    C = np.linalg.inv(np.asarray(K6, float))
    keep = np.ix_([0, 1, 2, 5], [0, 1, 2, 5])
    K = np.linalg.inv(C[keep])
    B = K[1:3, 1:3] - np.outer(K[1:3, 0], K[0, 1:3]) / K[0, 0]
    return dict(zip(QUANTITIES, (K[0, 0], B[0, 0], B[1, 1], 1.0 / C[5, 5])))


def solid(mesh) -> np.ndarray:
    return np.asarray(SolidSectionAnalysis(mesh).stiffness)
