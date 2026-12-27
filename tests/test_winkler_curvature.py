"""Winkler curvature correction of curved elements' sections (``sections.element_curvature``).

On a curved axis the fibres inside the bend are shorter than those outside, so the
section's axial and bending block is ``int E a a^T / g dA`` with ``g = 1 - z k_y - y k_z``.
Checked against the integrals themselves and, on a thick quarter-circle bar under a tip
moment, against the Winkler-Bach curved beam (rotation ``M L / (E A e R)``).
"""

import csv
import dataclasses
import os
import shutil

import numpy as np
import pytest
from scipy.integrate import quad

from anisotropic_section_model.section_analysis import SectionAnalysis

from onedfem.sections import element_curvature as with_curvature
from onedfem.sections import from_provider

E, G = 70e9, 26e9


def _rect(b, h):
    """b along z, h along y."""
    A, I_y, I_z = b * h, h * b**3 / 12, b * h**3 / 12
    return from_provider(SectionAnalysis.from_isotropic(E=E, G=G, A=A, I_p=I_y + I_z, I_YY=I_y, I_XX=I_z,
                                                        J_t=0.2 * b**3 * h, kappa=5 / 6, rho=2700.0))


def test_section_block_is_the_curved_fibre_integral():
    b, h, k = 0.1, 0.5, 1.0
    sa = _rect(b, h)
    D = with_curvature(sa, 0.0, k).stiffness
    g = lambda y: 1.0 - k * y                                   # noqa: E731
    ref = np.array([[quad(lambda y: E * b * f(y) * q(y) / g(y), -h / 2, h / 2)[0]
                     for q in (lambda y: 1.0, lambda y: -y)] for f in (lambda y: 1.0, lambda y: -y)])
    got = D[np.ix_([0, 2], [0, 2])]
    np.testing.assert_allclose(got, ref, rtol=1e-6)
    # first order: extension-bending coupling -k EI (here a_3 = -y, so D[eps, kappa_z] = -k EI_z)
    assert D[0, 2] == pytest.approx(-k * E * b * h**3 / 12, rel=0.05)
    # untouched: shear, torsion, and the other bending plane's coupling to this one
    S = sa.stiffness
    np.testing.assert_allclose(D[3:, 3:], S[3:, 3:])
    assert with_curvature(sa, 0.0, 0.0) is sa


def test_centre_of_curvature_inside_the_section_is_refused():
    with pytest.raises(ValueError, match="centre of curvature"):
        with_curvature(_rect(0.1, 0.5), 0.0, 10.0)


def _write_job(job, n, b, h, R, M):
    t = np.linspace(0.0, np.pi / 2, n + 1)
    xyz = np.column_stack([R * np.sin(t), R * (1 - np.cos(t)), 0 * t])
    job.mkdir(parents=True)
    (job / "grid.txt").write_text("[Grid]\n[node_id] [x] [y] [z]\n"
                                  + "".join(f"{i} {x:.15g} {y:.15g} {z:.15g}\n" for i, (x, y, z) in enumerate(xyz)))
    (job / "element.txt").write_text(
        "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] [bending_z_order] "
        "[shear_y_order] [shear_z_order] [torsion_order] [load_order]\n"
        + "".join(f"{e} {e} {e + 1} LinearTimoshenkoBeamElement3D 2 2 2 2 2 2 2\n" for e in range(n)))
    (job / "material.txt").write_text("[Material]\n[element_id] [E] [G] [nu] [rho]\n"
                                      + "".join(f"{e} {E} {G} 0.3 2700\n" for e in range(n)))
    A, I_y, I_z = b * h, h * b**3 / 12, b * h**3 / 12
    (job / "section.txt").write_text("[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
                                     + "".join(f"{e} {A} {I_y + I_z} {I_y} {I_z} {0.2 * b**3 * h} 0.8333 0.0\n"
                                               for e in range(n)))
    (job / "precurvature.txt").write_text("[Precurvature]\n[element_id] [k_x0] [k_y0] [k_z0]\n"
                                          + "".join(f"{e} 0 0 {1 / R}\n" for e in range(n)))
    (job / "prescribed_displacement.txt").write_text(
        "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type] [comment]\n"
        + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ"))))
    x, y, z = xyz[-1]
    (job / "point_load.txt").write_text("[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
                                        f"{x:.15g} {y:.15g} {z:.15g} 0 0 0 0 0 {M}\n")
    (job / "simulation_settings.txt").write_text(
        "[Simulation]\n[Type]\nstatic\n\n[Solver]\ntype = direct\ntolerance = 1e-12\nmax_iterations = 500\n")
    return A, I_z


def test_thick_curved_bar_follows_winkler_bach(tmp_path):
    from onedfem.workflow_orchestrator.run_job import process_job, setup_job_results_directory

    n, b, h, R, M = 16, 0.1, 0.5, 1.0, 1e5
    A, I_z = _write_job(tmp_path / "job", n, b, h, R, M)
    res = setup_job_results_directory("test_thick_curved_bar_follows_winkler_bach")
    try:
        process_job(str(tmp_path / "job"), res, {}, {}, force_serial=True, max_processes_per_job=1)
        with open(os.path.join(res, "primary_results", "global", "U_global.csv"), newline="") as fh:
            U = np.array([float(r[1]) for r in list(csv.reader(fh))[1:]]).reshape(n + 1, -1)
    finally:
        shutil.rmtree(res, ignore_errors=True)
    L = np.pi * R / 2
    e = R - h / np.log((R + h / 2) / (R - h / 2))              # centroid to neutral axis
    winkler = M * L / (E * A * e * R)
    straight = M * L / (E * I_z)
    assert U[n, 5] == pytest.approx(winkler, rel=2e-3)
    assert abs(winkler / straight - 1.0) > 0.01                 # the correction is what is measured


def _solid_rect():
    from anisotropic_section_model.solid.material import SolidMaterial
    from anisotropic_section_model.solid.mesh import SectionMesh
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    mesh = SectionMesh.rectangle(0.1, 0.03, 12, 4, SolidMaterial.isotropic(E, 0.3, 2700.0))
    return SectionAnalysis.from_solid(SolidSectionAnalysis(mesh))


# --- the integral 1d-fem did itself before contract 3.7, kept as the reference ---

def _local_winkler(section, k_y: float, k_z: float):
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
    points = _local_points(section)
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


def _local_points(section) -> np.ndarray:
    pts = section.axial_points
    if pts is None:
        raise ValueError(
            "the curvature correction needs the section's axial_points "
            "(a section with area and inertias)"
        )
    pts = np.asarray(pts, dtype=np.float64)
    if getattr(section, "source", None) == "isotropic" and pts.shape == (9, 3):
        return _local_rectangle_5x5(pts)
    return pts


def _local_rectangle_5x5(points: np.ndarray) -> np.ndarray:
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


@pytest.mark.parametrize("k", [(0.7, 0.0), (0.0, 1.3), (0.4, -0.9)])
def test_provider_correction_is_the_local_one_bit_for_bit(k):
    """Contract 3.7 moved the correction into the provider (``SectionAnalysis.with_curvature``);
    through the frame maps it is this package's former integral (``_local_winkler``), number
    for number."""
    from onedfem.sections import to_element_section

    for sb in (_solid_rect(), to_provider_iso()):
        el = to_element_section(sb)
        new, old = with_curvature(el, *k), _local_winkler(el, *k)
        for name in ("stiffness", "classical_stiffness", "benscoter_stiffness"):
            if getattr(old, name) is not None:
                np.testing.assert_array_equal(getattr(new, name), getattr(old, name))


def to_provider_iso():
    return SectionAnalysis.from_isotropic(E=E, G=G, A=0.003, J_t=1e-6, I_XX=2.5e-6, I_YY=2.25e-7)


def test_frames_round_trip():
    """The correction is the same section in B, the beam axes and the element frame."""
    from onedfem.sections import to_element_section, to_provider

    sb = _solid_rect()
    el = with_curvature(to_element_section(sb), 0.4, -0.9)
    np.testing.assert_allclose(to_provider(el).stiffness, to_provider(with_curvature(sb, 0.4, -0.9)).stiffness,
                               rtol=0, atol=1e-12 * np.abs(el.stiffness).max())
    np.testing.assert_allclose(to_provider(with_curvature(from_provider(sb), 0.4, -0.9)).stiffness,
                               to_provider(el).stiffness, rtol=0, atol=1e-12 * np.abs(el.stiffness).max())


def test_the_old_name_is_deprecated():
    from onedfem.pre_processing.element_library.section_curvature import with_curvature as old

    sa = _rect(0.05, 0.1)
    with pytest.warns(DeprecationWarning, match="element_curvature"):
        out = old(sa, 0.0, 1.0)
    np.testing.assert_array_equal(out.stiffness, with_curvature(sa, 0.0, 1.0).stiffness)
