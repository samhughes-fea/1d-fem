"""Ply helpers for the tests, on the section model's laminate-constitutive-model classes.

``ply_material`` takes the constants in the order the removed ``PlyMaterial`` took them,
and ``ply`` the order of the removed ``Ply`` (material, angle in degrees, thickness), so a
test reads as before while building LCM's ``MaterialCard`` and ``Ply``.
"""

from __future__ import annotations

from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply


def ply_material(E1, E2, G12, nu12, G13, G23, rho=0.0):
    """An LCM ``MaterialCard`` from a ply's in-plane and transverse shear constants."""
    return card_from_constants(E1, E2, G12, nu12, G13, G23, rho)


def isotropic_material(E, nu, rho=0.0):
    """An LCM ``MaterialCard`` of an isotropic material."""
    G = E / (2.0 * (1.0 + nu))
    return card_from_constants(E, E, G, nu, G, G, rho)


def ply(material, angle, thickness):
    """An LCM ``Ply``: ``material`` at ``angle`` degrees, ``thickness`` metres."""
    return make_ply(material, thickness, angle)
