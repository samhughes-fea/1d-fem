"""The mode-basis element's stiffness carries no stiffness of the translations (round-off guard)."""

from __future__ import annotations

import pathlib

import numpy as np
import pytest

from onedfem.pre_processing.element_library.linear.beam.fosdt.mode_basis.linear_mode_basis_3D import (
    TRANSLATION_ROUND_OFF,
    translation_free_stiffness,
)


def _stiffness(n: int = 8, seed: int = 0) -> np.ndarray:
    a = np.random.default_rng(seed).normal(size=(2 * n, 2 * n))
    return 1e10 * (a @ a.T)


def test_round_off_on_the_translations_is_removed_and_the_rest_kept():
    n = 8
    D = _stiffness(n)
    rows = np.arange(n, n + 3)
    D[rows, :] *= 1e-14
    D[:, rows] *= 1e-14
    out = translation_free_stiffness(D, n)
    assert not np.any(out[rows]) and not np.any(out[:, rows])
    keep = np.setdiff1d(np.arange(2 * n), rows)
    np.testing.assert_array_equal(out[np.ix_(keep, keep)], D[np.ix_(keep, keep)])   # q' of u, v, w kept too
    assert out is not D


def test_a_real_stiffness_of_a_translation_is_refused():
    n = 8
    D = _stiffness(n)
    D[n + 2, n + 2] = 100.0 * TRANSLATION_ROUND_OFF * np.abs(D).max()
    with pytest.raises(ValueError, match="translations u, v, w"):
        translation_free_stiffness(D, n, element_id=3)


def test_a_curved_or_twisted_basis_keeps_its_translation_terms():
    """On a curved or twisted beam a translation strains (``gamma = u' + k x u``): the terms are
    true, the section model's are about 1e-4 of D's largest, and D is kept as it is."""
    pytest.importorskip("anisotropic_section_model")
    import test_mode_basis_job as job
    import test_thermal_load as T
    from anisotropic_section_model.section_analysis import SectionAnalysis
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    mesh = T._mesh(job._box_section())
    for rates in ((0.05, 0.0, 0.0), (0.0, 0.1, 0.0)):
        mb = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=rates), 1,
                                        mode_basis="beam", mode_basis_modes=0).mode_basis
        D, n = np.asarray(mb.stiffness), mb.n
        assert np.abs(D[n:n + 3]).max() > 1e3 * TRANSLATION_ROUND_OFF * np.abs(D).max()
        np.testing.assert_array_equal(translation_free_stiffness(D, n, rates=mb.rates), D)


def test_a_free_heated_mode_basis_beam_bends_exactly(tmp_path: pathlib.Path):
    """Without the guard the provider's round-off (5e-14 of D) bent this 8 m box by 6e-6 to 1.3e-5,
    depending on the BLAS; with it the tip is exact to the classic elements' 3e-9."""
    pytest.importorskip("anisotropic_section_model")
    import test_mode_basis_job as job
    import test_thermal_load as T

    dT, gy, gz = 80.0, 200.0, -500.0
    U, _ = T._solve(tmp_path, "free", job.MB, T._mesh(job._box_section()), T.ISO, [dT, gy, gz, 0, 0, 0], ("beam", 0))
    L, a = T.L, T.ALPHA
    tip = np.array([a * dT * L, -a * gy * L**2 / 2, -a * gz * L**2 / 2, a * gz * L, -a * gy * L])
    np.testing.assert_allclose(U[-1, [0, 1, 2, 4, 5]], tip, rtol=1e-7)
