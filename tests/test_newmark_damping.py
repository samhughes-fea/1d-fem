"""Linear Newmark with damping against the exact damped oscillator.

``u'' + 2 zeta w u' + w^2 u = 0`` from ``u = 1``. The damping terms of the effective stiffness
and load were ``gamma / (beta dt) - 1`` and ``dt (gamma / beta - 1)``, which are not the
Newmark terms, so a damped run did not converge as the step fell. The trapezoidal rule is
second order: halving the step divides the error by four.
"""

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from onedfem.processing.transient.time_integration import newmark_integrate


def _exact(t, w, zeta):
    wd = w * np.sqrt(1.0 - zeta ** 2)
    return np.exp(-zeta * w * t) * (np.cos(wd * t) + zeta * w / wd * np.sin(wd * t))


@pytest.mark.parametrize("zeta", [0.0, 0.1])
def test_damped_oscillator_second_order(zeta):
    w = 10.0
    K, M, C = (csr_matrix([[v]]) for v in (w * w, 1.0, 2.0 * zeta * w))
    errs = []
    for dt in (0.01, 0.005):
        t = np.arange(0.0, 2.0 + 0.5 * dt, dt)
        U, _, _ = newmark_integrate(K, M, C, np.ones(1), np.zeros(1), t, lambda _t: np.zeros(1))
        errs.append(np.abs(U[:, 0] - _exact(t, w, zeta)).max())
    assert errs[0] < 0.02
    assert errs[0] / errs[1] == pytest.approx(4.0, rel=0.05)
