"""Gauss-point fields drawn over 2D section elements (post_processing/solid/gauss_projection)."""

import numpy as np
import pytest

from onedfem.post_processing.solid.gauss_projection import element_patches
from onedfem.sections import section_import

CORNERS = {"T6": [(0.0, 0.0), (2.0, 0.1), (0.3, 1.0)], "Q8": [(0.0, 0.0), (2.0, 0.1), (2.2, 1.0), (0.3, 1.2)]}


@pytest.mark.parametrize("kind", ["T6", "Q8"])
def test_patches_tile_the_element_and_reproduce_a_linear_field(kind):
    shape, quadrature = section_import("solid.elements", "shape"), section_import("solid.elements", "quadrature")
    C = np.array(CORNERS[kind])
    X = np.vstack([C, 0.5 * (C + np.roll(C, -1, axis=0))])

    def field(p):
        return 3.0 + 2.0 * p[..., 0] - 5.0 * p[..., 1]

    gauss = np.array([field(shape(kind, *q)[0] @ X) for q in quadrature(kind)[0]])
    polys, values = element_patches(X, range(len(X)), gauss, n_sub=3)

    def area(P):
        return 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])

    assert sum(area(P) for P in polys) == pytest.approx(area(C), rel=1e-12)
    assert all(area(P) > 0.0 for P in polys)
    assert values == pytest.approx([field(P.mean(axis=0)) for P in polys], rel=1e-9)


@pytest.mark.parametrize("kind", ["T6", "Q8"])
def test_own_shape_functions_and_gauss_points_match_the_provider(kind):
    """1d-fem keeps its own copies (the provider's element module is internal): same
    Gauss points in the same order, and the same shape functions in the same node order."""
    from onedfem.post_processing.solid import gauss_projection as gp

    shape, quadrature = section_import("solid.elements", "shape"), section_import("solid.elements", "quadrature")
    points = quadrature(kind)[0]
    assert gp._gauss_points(kind) == pytest.approx(points, abs=1e-15)
    rng = np.random.default_rng(3)
    samples = rng.uniform(0.0, 0.5, size=(5, 2)) if kind == "T6" else rng.uniform(-1.0, 1.0, size=(5, 2))
    for xi, eta in [*points, *samples]:
        assert gp._shape_values(kind, xi, eta) == pytest.approx(shape(kind, xi, eta)[0], abs=1e-14)
