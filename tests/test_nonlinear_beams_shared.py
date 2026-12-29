"""Two checks every large-displacement beam element has to pass.

**A tiny load gives the linear answer**, in both bending planes, for 1, 2 and 10 load steps
(numerics; reference: the linear element of the same theory on the same mesh). The tip turns by
about 1e-3 rad, where the geometric nonlinearity changes a deflection by about its square, 1e-6.
The tolerance, 1e-4, is well above that and well below any fault worth finding.

**A section that is the same in y and z bends the same in both planes** at a moderate rotation,
about 0.24 rad, in 1 and in 4 load steps (numerics; reference: symmetry, so the exact answer of
the difference is zero). The tolerance, 1e-6 of the deflection, is what Newton's stopping rule
leaves. The first check cannot see a wrong term that grows with the rotation; this one can.

An element that fails for a logged bug is a strict expected failure that names it, so its fix has
to take the mark away.
"""

from __future__ import annotations

import csv
import functools
import sys
from pathlib import Path

import numpy as np
import pytest

from onedfem.pre_processing.element_library.element_factory import ElementFactory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples" / "_shared"))

L, N_EL, SIDE, WALL = 1.0, 2, 0.1, 0.005
E, NU, G = 1e7, 0.3, 1e7 / 2.6
TINY, MODERATE = 1e-3, 0.25                      # tip rotation of the linear beam, P L^2 / (2 E I)
TOL_LINEAR, TOL_PLANES = 1e-4, 1e-6
SLOW_STEPS = (4, 10)                             # run with the slow tests: 1 and 2 steps find the same faults

#: the linear element of the same theory, where the name does not say it
TWIN = {"CorotationalBeamElement3D": "LinearTimoshenkoBeamElement3D",
        "GeometricallyExactShearDeformableBeam3D": "LinearTimoshenkoBeamElement3D",
        "GEBTUnshearableBeamElement3D": "LinearEulerBernoulliBeamElement3D"}
ELEMENTS = sorted(ElementFactory.NONLINEAR_ELEMENT_CLASS_MAP)


def _twin(name: str) -> str:
    if name in TWIN:
        return TWIN[name]
    for family in ("Nonlinear", "UpdatedLagrangian", "Corotational"):
        if name.startswith(family):
            return "Linear" + name[len(family):]
    raise KeyError(name)


def _section_kind(name: str) -> str:
    """The section the element needs: a solid square, a square tube of walls, or its 2D mesh."""
    if ElementFactory.capability(name, "needs_mode_basis", False):
        return "mesh"
    return "walls" if ElementFactory.capability(name, "restrained_warping", False) else "square"


def _inertia(kind: str) -> float:
    if kind == "square":
        return SIDE ** 4 / 12
    a, b = SIDE + WALL, SIDE - WALL              # the tube's midline is SIDE wide
    return (a ** 4 - b ** 4) / 12


def _write(job, element: str, kind: str, fy: float, fz: float, steps: int) -> None:
    def w(name, text):
        (job / name).write_text(text, encoding="utf-8")

    job.mkdir(parents=True)
    w("grid.txt", "[Grid]\n[node_id] [x] [y] [z]\n"
      + "".join(f"{i} {i * L / N_EL:.15g} 0 0\n" for i in range(N_EL + 1)))
    warping = kind == "walls" and not ElementFactory.capability(element, "cross_section_modes", False)
    w("element.txt", "[Element]\n[element_id] [node1] [node2] [element_type] [axial_order] [bending_y_order] "
      "[bending_z_order] [shear_y_order] [shear_z_order] [torsion_order] [load_order]" + " [warping]" * warping + "\n"
      + "".join(f"{e} {e} {e + 1} {element} 2 2 2 1 1 2 2{' 1' * warping}\n" for e in range(N_EL)))
    w("material.txt", "[Material]\n[element_id] [E] [G] [nu] [rho]\n"
      + "".join(f"{e} {E:g} {G:.12g} {NU} 1\n" for e in range(N_EL)))
    A, inertia = SIDE ** 2, SIDE ** 4 / 12
    w("section.txt", "[Section]\n[element_id] [A] [I_x] [I_y] [I_z] [J_t] [kappa] [alpha]\n"
      + "".join(f"{e} {A:g} {2 * inertia:.12g} {inertia:.12g} {inertia:.12g} {0.1406 * SIDE ** 4:.12g} {5 / 6:.12g} 0\n"
                for e in range(N_EL)))
    extra = ("Q*",) if kind != "square" else ()
    w("prescribed_displacement.txt", "[Prescribed Displacement]\n[id] [node_id] [dof] [value] [type]\n"
      + "".join(f"{i} 0 {d} 0.0 displacement\n" for i, d in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ") + extra)))
    w("point_load.txt", "[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n"
      f"{L:g} 0 0 0 {fy:.15g} {fz:.15g} 0 0 0\n")
    w("simulation_settings.txt", "[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-9\n"
      "relative_tolerance = 1e-10\nrelative_reference = first_residual\nmax_iterations = 60\n\n"
      f"[Solver]\ntype = direct\ntolerance = 1e-12\n\n[Nonlinear]\nnum_increments = {steps}\nline_search = false\n")
    if kind == "square":
        return
    if kind == "mesh":
        from anisotropic_section_model.solid.mesh import SectionMesh

        import thin_walled_jobs as common
        from onedfem.interfaces.blade.solid_sections import write_section_mesh_2d

        tw = common.build_analysis(_tube(common))
        write_section_mesh_2d(str(job / "section_mesh_2d.txt"),
                              {1: SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=6)})
        w("element_section.txt", "[Element_Section]\n[element_id] [section_id] [basis] [modes]\n"
          + "".join(f"{e} 1 beam 0\n" for e in range(N_EL)))
        return
    h = SIDE / 2
    w("laminate.txt", "[Ply_Material]\n[material_id] [E1] [E2] [G12] [nu12] [G13] [G23] [rho]\n"
      f"1 {E:g} {E:g} {G:.12g} {NU} {G:.12g} {G:.12g} 1\n"
      f"[Laminate]\n[laminate_id] [ply] [material_id] [angle_deg] [thickness]\n1 1 1 0.0 {WALL}\n")
    w("section_geometry.txt", "[Section_Point]\n[section_id] [point_id] [y] [z]\n"
      f"1 1 {-h} {-h}\n1 2 {h} {-h}\n1 3 {h} {h}\n1 4 {-h} {h}\n"
      "[Section_Wall]\n[section_id] [wall_id] [point_start] [point_end] [laminate_id]\n"
      "1 1 1 2 1\n1 2 2 3 1\n1 3 3 4 1\n1 4 4 1 1\n")
    modes = ElementFactory.capability(element, "cross_section_modes", False)
    w("element_section.txt", "[Element_Section]\n[element_id] [section_id]" + " [modes] [shear_modes]" * modes + "\n"
      + "".join(f"{e} 1{' 1 0' * modes}\n" for e in range(N_EL)))


def _tube(common):
    h = SIDE / 2
    material = {1: common.Material(E, E, G, NU, G, G, 1.0)}
    return common.SectionSpec({1: (-h, -h), 2: (h, -h), 3: (h, h), 4: (-h, h)},
                              [(1, 1, 2, 1), (2, 2, 3, 1), (3, 3, 4, 1), (4, 4, 1, 1)], material, {1: [(1, 0.0, WALL)]})


@pytest.fixture(scope="module")
def tip(tmp_path_factory):
    """``tip(element, kind, rotation_y, rotation_z, steps)``: the tip's six displacements at the full
    load, whose two parts would turn a linear beam by the given angles."""
    from onedfem.workflow_orchestrator.run_job import process_job

    @functools.lru_cache(maxsize=None)
    def run(element, kind, in_y, in_z, steps):
        root = tmp_path_factory.mktemp("beam")
        P = 2 * E * _inertia(kind) / L ** 2
        _write(root / "job", element, kind, P * in_y, P * in_z, steps)
        res = root / "results"
        for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                    "logs", "maps", "diagnostics"):
            (res / sub).mkdir(parents=True)
        process_job(str(root / "job"), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
        with open(res / "logs" / "newton_history.csv", newline="", encoding="utf-8") as f:
            done = [float(r["load_factor"]) for r in csv.DictReader(f) if r["residual_ok"].strip() == "1"]
        assert done and done[-1] > 1.0 - 1e-12, f"{element}: Newton stopped short of the full load"
        U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1)[:, 1]
        return U.reshape(N_EL + 1, -1)[-1, :6]

    return run


def _bugs(cases, faults):
    out = []
    for name, steps in cases:
        why = faults(name, steps)
        out.append(pytest.param(name, steps, id=f"{name}-{steps}",
                                marks=[pytest.mark.xfail(strict=True, reason=why)] * bool(why)
                                + [pytest.mark.slow] * (steps in SLOW_STEPS)))
    return out


def _plane_faults(name, steps):
    if name == "CorotationalBeamElement3D":
        return "EL-009 (#382): does not converge, since a rigid rotation stretches it"
    return None


@pytest.mark.parametrize("name, steps", _bugs([(n, s) for n in ELEMENTS for s in (1, 2, 10)], lambda *_: None))
def test_a_tiny_load_gives_the_linear_answer_in_both_planes(tip, name, steps):
    kind = _section_kind(name)
    linear = tip(_twin(name), kind, TINY, TINY, 1)
    got = tip(name, kind, TINY, TINY, steps)
    bending = [1, 2, 4, 5]                       # UY, UZ, RY, RZ
    np.testing.assert_allclose(got[bending], linear[bending], rtol=TOL_LINEAR)


@pytest.mark.parametrize("name, steps", _bugs([(n, s) for n in ELEMENTS for s in (1, 4)], _plane_faults))
def test_a_symmetric_section_bends_the_same_in_both_planes(tip, name, steps):
    kind = _section_kind(name)
    ux, uy, _, _, _, rz = tip(name, kind, MODERATE, 0.0, steps)
    vx, _, uz, _, ry, _ = tip(name, kind, 0.0, MODERATE, steps)
    np.testing.assert_allclose([vx, uz, -ry], [ux, uy, rz], rtol=0, atol=TOL_PLANES * abs(uy))


UPDATED = [n for n in ELEMENTS if n.startswith("UpdatedLagrangian")]


def _cantilever(tmp_path, monkeypatch, element, axial, lateral, steps, elements=8):
    """Tip displacements of a longer mesh of the solid square under an axial and a z force."""
    from onedfem.workflow_orchestrator.run_job import process_job

    monkeypatch.setitem(globals(), "N_EL", elements)
    job = tmp_path / f"{element}_{steps}"
    _write(job, element, "square", 0.0, lateral, steps)
    (job / "point_load.txt").write_text(
        f"[Point load]\n[x] [y] [z] [F_x] [F_y] [F_z] [M_x] [M_y] [M_z]\n{L:g} 0 0 {axial:.15g} 0 {lateral:.15g} 0 0 0\n",
        encoding="utf-8")
    res = tmp_path / f"{element}_{steps}_results"
    for sub in ("element_stiffness_matrices", "element_force_vectors", "primary_results", "secondary_results",
                "logs", "maps", "diagnostics"):
        (res / sub).mkdir(parents=True)
    process_job(str(job), str(res), {}, {}, force_serial=True, max_processes_per_job=1)
    U = np.loadtxt(res / "primary_results" / "global" / "U_global.csv", delimiter=",", skiprows=1)[:, 1]
    return U.reshape(elements + 1, -1)[-1, :6]


@pytest.mark.parametrize("name", UPDATED)
def test_updated_lagrangian_column_keeps_its_compression_between_steps(tmp_path, monkeypatch, name):
    """A cantilever compressed to half its buckling load, with a tiny side force, in 4 steps: the
    deflection is the beam-column's, ``F (tan kL - kL) / (k^3 EI)``, twice the unloaded beam's
    (equations). Tolerance 1 %: 8 elements and the shear strain leave 0.4 % or less."""
    EI = E * _inertia("square")
    P = 0.5 * np.pi ** 2 * EI / (4 * L ** 2)
    k, side = np.sqrt(P / EI), 1e-4 * EI
    uz = _cantilever(tmp_path, monkeypatch, name, -P, side, 4)[2]
    assert uz == pytest.approx(side * (np.tan(k * L) - k * L) / (k ** 3 * EI), rel=0.01)


def test_updated_lagrangian_steps_converge_to_the_elastica(tmp_path, monkeypatch):
    """A cantilever under a dead tip force ``P L^2 / EI = 1`` deflects 0.30172 L (Bisshopp and
    Drucker 1945, published study). The error left in each step is of the step's rotation squared, so
    it falls about in proportion to the number of steps. Tolerance 1 % with 16 steps, of which the
    mesh of 16 elements and the axial strain, which the elastica leaves out, take 0.5 %."""
    EI = E * _inertia("square")
    err = [_cantilever(tmp_path, monkeypatch, "UpdatedLagrangianEulerBernoulliBeamElement3D", 0.0, EI / L ** 2, n, 16)[2]
           / (0.30172 * L) - 1 for n in (2, 16)]
    assert abs(err[1]) < 0.01 and abs(err[1]) < 0.3 * abs(err[0])
