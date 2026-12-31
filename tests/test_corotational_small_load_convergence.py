"""Bug EL-018: corotational and GEBT beams converge at small loads under the default Newton settings.

Their chord stretch was ``l - l0``, whose rounding error ``eps l0`` gives an internal force
error of about ``eps EA`` in every element whatever the load: 3.4e-7 N on a steel cantilever of
1e-3 m^2, above the default absolute tolerance of 1e-8 N, while the Newton correction (2e-16 m)
stayed above the round-off rule's ``100 eps ||U||`` (1e-18 m at a 1 N load). The job stopped
at its start state, marked partial, with every result zero (D10 EL-018).

Checks: the chord stretch against the exact one (equations, to 1e-12 of it), and the job at a
1 N load against the linear beam of the same theory (code to code: at this load the two agree to the
nonlinear terms, which are of the order of the rotations, 3e-5 of the tip motion here; tolerance 1e-4).
"""

from __future__ import annotations

import numpy as np
import pytest

from onedfem.pre_processing.element_library.nonlinear.large_rotations.corotational import battini_p_batch
from tests.test_nonlinear_static_reactions import read_summary, read_vector, run_job_folder, write_cantilever_job

DEFAULTS = "[Simulation]\n[Type]\nstatic_nonlinear\n"
STATIC = "[Simulation]\n[Type]\nstatic\n"


def test_chord_stretch_has_no_cancellation():
    """Twenty skew chords of 0.3 m at random places, each stretched by 1e-12 m along itself: the
    stretch to 1e-12 of itself (``l - l0`` was off by up to 9e-5 of it, an error of about
    ``eps l0``)."""
    rng = np.random.default_rng(0)
    for _ in range(20):
        X1, a = rng.normal(size=3), rng.normal(size=3)
        X2 = X1 + 0.3 * a / np.linalg.norm(a)
        l0 = float(np.linalg.norm(X2 - X1))
        U = np.zeros((1, 12))
        U[0, 6:9] = 1e-12 * (X2 - X1) / l0
        p = battini_p_batch(U, X1, X2, np.eye(3), l0, lambda U, p: np.zeros((U.shape[0], 0)), 0)
        assert p[0, 6] == pytest.approx(1e-12, rel=1e-12, abs=0.0)


@pytest.mark.parametrize("etype, linear", [
    ("CorotationalTimoshenkoBeamElement3D", "LinearTimoshenkoBeamElement3D"),
    ("CorotationalEulerBernoulliBeamElement3D", "LinearEulerBernoulliBeamElement3D"),
    ("GEBTUnshearableBeamElement3D", "LinearEulerBernoulliBeamElement3D"),
])
def test_small_tip_load_converges_with_default_settings(tmp_path, etype, linear):
    """1 N tip load in all six components, default Newton settings: converged, and the tip as the
    linear beam's of the same theory. Before the fix Newton stalled at 3.4e-7 N for 50 iterations and the
    job wrote zeros."""
    load = [(2.0, 0, 0, 1.0, -0.5, 0.3, 0.05, 0.02, -0.01)]
    out = run_job_folder(write_cantilever_job(tmp_path / "nl", etype, point=load, settings=DEFAULTS), tmp_path / "o1")
    assert read_summary(out)["newton_converged"] == "True"
    ref = run_job_folder(write_cantilever_job(tmp_path / "lin", linear, point=load,
                                              settings=STATIC), tmp_path / "o2")
    tip, tip_ref = read_vector(out, "U_global.csv")[-6:], read_vector(ref, "U_global.csv")[-6:]
    np.testing.assert_allclose(tip, tip_ref, rtol=0, atol=1e-4 * np.abs(tip_ref).max())
