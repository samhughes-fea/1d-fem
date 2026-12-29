"""Measurement: a steel cantilever with its tip in water, frequencies in water over frequencies in air.

D. Sedlar, Z. Lozina, D. Vucina, "Experimental investigation of the added mass of the cantilever beam partially
submerged in water", Tehnicki vjesnik 18(4), 2011, 589-594, https://hrcak.srce.hr/file/111982, Table 1: 650 x 50 x
10 mm, the last tenth in water, in the larger (50 x 25 cm) of two tanks. ``docs/v/V22_beam_partly_in_water.md``
gives the results and explains the tolerance.
"""

from __future__ import annotations

import shutil

import numpy as np

from tests.test_added_mass import _cantilever
from tests.test_added_mass_matrix import _add, _assembled, _flap_frequencies

L, WIDTH, THICK, STEEL, WATER = 0.65, 0.05, 0.01, 7800.0, 1000.0      # the paper's dimensions and density
AIR = np.array([18.14, 112.07, 327.57, 629.59])                       # Hz
LARGER_TANK = np.array([16.93, 106.99, 320.71, 618.94])
TOLERANCE = 0.015


def test_strip_added_mass_against_a_beam_with_its_tip_in_water():
    n = 40                                                            # the last 4 elements are the wet tenth
    built = _cantilever(n_elem=n, L=L, rho=STEEL, section_values={
        "A": WIDTH * THICK, "I_y": WIDTH * THICK**3 / 12, "I_z": THICK * WIDTH**3 / 12,
        "I_x": WIDTH * THICK * (WIDTH**2 + THICK**2) / 12, "J_t": WIDTH * THICK**3 / 3})
    try:
        K, M, ndof = _assembled(built)
        air = _flap_frequencies(K, M, ndof, 4)

        def ratio(times):
            strip = np.where(np.arange(n) >= n - n // 10, times * WATER * np.pi * (WIDTH / 2) ** 2, 0.0)
            wet, _ = _add(built, {"added_mass": {"model": "strip_heave", "mass_per_length": strip}}, M)
            return _flap_frequencies(K, wet.toarray(), ndof, 4) / air

        measured = LARGER_TANK / AIR
        computed = ratio(1.0)
        np.testing.assert_allclose(computed, measured, rtol=TOLERANCE)
        assert np.all(computed < measured)       # strip theory leaves out the flow round the tip: too much water
        # the check is sharp enough to see half or twice the added mass
        for times in (0.5, 2.0):
            assert np.abs(ratio(times) / measured - 1).max() > TOLERANCE
    finally:
        shutil.rmtree(built["temp"], ignore_errors=True)
