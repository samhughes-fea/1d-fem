"""LinearGeneralisedModeBeamElement3D on a provider's mode basis (contract 3.5, docs/r/R23)."""

from __future__ import annotations

import importlib
import os
import shutil
import tempfile
import warnings

import numpy as np
import pytest

from onedfem.pre_processing.element_library.element_factory import ElementFactory
from onedfem.pre_processing.element_library.dof_layout import mesh_dof_per_node

asm = pytest.importorskip("anisotropic_section_model")
if not hasattr(asm.section_analysis.SectionAnalysis, "__dataclass_fields__") or \
        "mode_basis" not in asm.section_analysis.SectionAnalysis.__dataclass_fields__:
    pytest.skip("the section provider has no mode_basis (contract 3.5)", allow_module_level=True)

from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate  # noqa: E402

MB = "LinearGeneralisedModeBeamElement3D"
TIM = "LinearTimoshenkoBeamElement3D"


def _solid(angle: float = 0.0, rho: float = 2700.0) -> SolidSectionAnalysis:
    from anisotropic_section_model.thin_walled.laminate import Ply, PlyMaterial

    E, nu = 70e9, 0.3
    G = E / (2.0 * (1.0 + nu))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        mat = PlyMaterial(E1=E, E2=0.1 * E if angle else E, G12=G, nu12=nu, G13=G, G23=G, rho=rho)
        lam = WallLaminate([Ply(mat, angle, 1e-3), Ply(mat, angle, 1e-3)])
    b, h = 0.3, 0.12
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}, elements_along=6))


@pytest.fixture(scope="module")
def box():
    return _solid()


@pytest.fixture(scope="module")
def coupled_box():
    return _solid(30.0)


def _ed(etype: str, n_el: int, sa) -> dict:
    o = {"axial": 2, "bending_y": 2, "bending_z": 2, "shear_y": 2, "shear_z": 2, "torsion": 2, "load": 2}
    ed = {
        "ids": np.arange(n_el),
        "connectivity": np.column_stack([np.arange(n_el), np.arange(1, n_el + 1)]),
        "types": np.array([etype] * n_el),
        "warping": np.zeros(n_el, dtype=np.int8),
        "integration_orders": {k: np.full(n_el, v) for k, v in o.items()},
        "section_analysis_per_element": tuple([sa] * n_el),
    }
    if etype == MB:
        ed["extra_dofs"] = np.full(n_el, sa.mode_basis.n - 6)
    return ed


def _elements(etype: str, sa, L: float, n_el: int, jr: str):
    Cls = getattr(importlib.import_module(ElementFactory.ELEMENT_CLASS_MAP[etype]), etype)
    ed = _ed(etype, n_el, sa)
    x = np.linspace(0.0, L, n_el + 1)
    coords = np.column_stack([x, 0 * x, 0 * x])
    mat = {k: np.full(n_el, v) for k, v in dict(E=70e9, G=27e9, nu=0.3, rho=0.0).items()}
    sec = {k: np.full(n_el, v) for k, v in dict(A=1e-3, I_x=0.0, I_y=1e-8, I_z=1e-8, J_t=1e-9, kappa=5 / 6,
                                                alpha=0.0, y_sc=0.0, z_sc=0.0, Gamma=1e-9).items()}
    out = []
    for e in range(n_el):
        el = Cls(element_id=e, element_dictionary=ed, grid_dictionary={"coordinates": coords},
                 material_dictionary=mat, section_dictionary=sec,
                 point_load_array=np.empty((0, 9)), distributed_load_array=np.empty((0, 9)), job_results_dir=jr)
        el.logger_operator = None
        out.append(el)
    return out, mesh_dof_per_node(ed)


class _Job:
    def __enter__(self):
        self.root = tempfile.mkdtemp()
        jr = os.path.join(self.root, "job")
        for sub in ("element_stiffness_matrices", "element_force_vectors", "logs"):
            os.makedirs(os.path.join(jr, sub), exist_ok=True)
        return jr

    def __exit__(self, *exc):
        shutil.rmtree(self.root, ignore_errors=True)


def cantilever(etype: str, sa, L: float, n_el: int, tip: dict, root_rows=None) -> np.ndarray:
    """Tip loads on the six standard DOFs; the root holds its six standard DOFs, plus the rows
    ``root_rows`` (k, n) of the mode amplitudes when given (``R q = 0``). Returns nodal U."""
    with _Job() as jr:
        els, dpn = _elements(etype, sa, L, n_el, jr)
        n = dpn * (n_el + 1)
        K = np.zeros((n, n))
        for el in els:
            g = el.assemble_global_dof_indices()
            K[np.ix_(g, g)] += el.element_stiffness_matrix().K_e
    F = np.zeros(n)
    for local, val in tip.items():
        F[dpn * n_el + local] = val
    # constraints at the root node: q = N r with R N = 0
    R = np.eye(dpn)[:6] if root_rows is None else np.vstack([np.eye(dpn)[:6], root_rows])
    _, s, Vt = np.linalg.svd(R)
    rank = int(np.sum(s > 1e-10 * s.max()))
    Nroot = Vt[rank:].T                                     # (dpn, dpn - rank)
    T = np.zeros((n, n - dpn + Nroot.shape[1]))
    T[:dpn, :Nroot.shape[1]] = Nroot
    T[dpn:, Nroot.shape[1]:] = np.eye(n - dpn)
    r = np.linalg.solve(T.T @ K @ T, T.T @ F)
    return (T @ r).reshape(n_el + 1, dpn)


TIP_LOADS = {0: 1e4, 1: 1e3, 2: 2e3, 3: 300.0, 4: 150.0, 5: -80.0}


@pytest.mark.parametrize("which", ["box", "coupled_box"])
def test_beam_basis_reproduces_the_timoshenko_beam(which, request):
    """With the beam basis (plane-section motions + Saint-Venant warping) and the warping free
    at the root, tip loads give the Timoshenko element's response on the same 6 x 6.

    The basis' own end layers (its projected equation has roots of |lambda| ~ 15 /m besides
    the twelve central ones) shift the root's rotation by a constant times the shear force,
    which moves the tip deflection by that times the length: 0.45 % at L = 2 m, 0.03 % at
    L = 8 m, the same with 64 or 256 elements. The interior is the Saint-Venant beam."""
    sa = SectionAnalysis.from_solid(request.getfixturevalue(which), mode_basis="beam")
    L = 8.0
    ref = cantilever(TIM, sa, L, 64, TIP_LOADS)[-1, :6]
    got = cantilever(MB, sa, L, 64, TIP_LOADS)[-1, :6]
    np.testing.assert_allclose(got, ref, rtol=1e-3, atol=1e-3 * np.abs(ref).max())


def test_converges_with_the_span_mesh(box):
    sa = SectionAnalysis.from_solid(box, mode_basis="beam")
    L = 2.0
    ref = cantilever(MB, sa, L, 256, TIP_LOADS)[-1, :6]
    errs = [np.abs(cantilever(MB, sa, L, n, TIP_LOADS)[-1, :6] - ref).max() for n in (8, 16, 32)]
    assert errs[2] < errs[1] < errs[0]
    assert errs[1] / errs[2] > 3.0                         # second order


def test_rigid_motions_and_mass(box):
    sa = SectionAnalysis.from_solid(box, mode_basis="solid_gbt", mode_basis_modes=4)
    with _Job() as jr:
        (el,), dpn = _elements(MB, sa, 1.5, 1, jr)
        K = el.element_stiffness_matrix().K_e
        M = el.element_mass_matrix().M_e
        n = el._n_dof
        assert np.allclose(K, K.T) and np.linalg.eigvalsh(K / np.abs(K).max()).min() > -1e-12
        assert int(np.sum(np.linalg.eigvalsh(K / np.abs(K).max()) < 1e-12)) == 6
        x1, x2 = 0.0, 1.5
        for j in range(3):                                  # translations
            q = np.zeros(n)
            q[[j, 6 + j]] = 1.0
            assert abs(q @ K @ q) < 1e-12 * np.abs(K).max()
        q = np.zeros(n)
        q[[3, 9]] = 1.0                                     # rigid twist
        assert abs(q @ K @ q) < 1e-12 * np.abs(K).max()
        q = np.zeros(n)                                     # rigid rotation about z: v = x theta, theta_z = 1
        q[[1, 7]] = [x1, x2]
        q[[5, 11]] = 1.0
        assert abs(q @ K @ q) < 1e-10 * np.abs(K).max()
        q = np.zeros(n)                                     # about y: w = -x theta, theta_y = 1
        q[[2, 8]] = [-x1, -x2]
        q[[4, 10]] = 1.0
        assert abs(q @ K @ q) < 1e-10 * np.abs(K).max()
        q = np.zeros(n)
        q[[1, 7]] = 1.0
        assert q @ M @ q == pytest.approx(sa.mass["m"] * 1.5, rel=1e-10)


def test_clamped_warping_stiffens_and_extra_fields_soften(box):
    """Holding every amplitude at the root (a clamp) stiffens the twist against the free
    warping; the solid GBT basis, a superset of the beam one, only softens the response."""
    sa_b = SectionAnalysis.from_solid(box, mode_basis="beam")
    sa_g = SectionAnalysis.from_solid(box, mode_basis="solid_gbt", mode_basis_modes=4)
    L, n_el = 1.0, 48
    torque = {3: 500.0}
    free = cantilever(MB, sa_b, L, n_el, torque)[-1, 3]
    clamp = cantilever(MB, sa_b, L, n_el, torque, root_rows=sa_b.mode_basis.support_rows("clamp")[6:])[-1, 3]
    assert 0 < clamp < free
    gbt = cantilever(MB, sa_g, L, n_el, torque)[-1, 3]
    assert gbt >= free * (1 - 1e-9)


def test_refuses_a_section_without_a_basis(box):
    sa = SectionAnalysis.from_solid(box)
    with _Job() as jr:
        with pytest.raises((ValueError, AttributeError, KeyError, TypeError)):
            _elements(MB, sa, 1.0, 1, jr)
