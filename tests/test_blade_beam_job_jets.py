"""Blade beam jobs read from the geometry kernel's section jets (``blade_beam_job(probe=...)``).

The kernel's ``blade.probe(field, s, plane)`` returns the section jet at arc length ``s``
(kernel decisions 0041 and 0044). The first tests read a stand-in jet built from the
pinned kernel's own cuts, so they run without the probe: they check how the jet's
placement (frame, Darboux vector, plane basis) becomes the element's twist rate,
curvatures and ``[twist]`` column. The last ones probe the kernel's blade field and skip
on a kernel without ``blade.probe``.
"""

from __future__ import annotations

import functools
import os
from dataclasses import dataclass, field

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402

from onedfem.interfaces.blade.blade_beam_job import blade_beam_job, blade_to_job, job_to_blade  # noqa: E402
from onedfem.pre_processing.element_library.element_frame import arc_geometry, straight_frame  # noqa: E402
from onedfem.pre_processing.parsing.precurvature_parser import parse_precurvature  # noqa: E402
from test_blade_beam_job import LAMS, SHELL_TIP, WINGS, run  # noqa: E402

AF = Airfoil.naca4("0024")


def geometry(stations, **kw):
    kw.setdefault("trailing_edge", "pinch")
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3,
                         **kw)


def _rz(angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


# -- a stand-in jet: the pinned kernel's z cut with a placement written by hand -------------


@dataclass
class Placement:
    point: np.ndarray
    frame: np.ndarray
    kappa: np.ndarray
    basis: np.ndarray = field(default_factory=lambda: np.eye(3))


@dataclass
class Jet:
    """What ``blade_beam_job`` reads of a section jet: ``z``, ``plane``, ``placement``,
    ``cut`` and the cut's ``mid_surface()`` and ``wall(label)``."""

    z: float
    plane: str
    placement: Placement
    cut: object

    def mid_surface(self):
        return self.cut.mid_surface()

    def wall(self, label):
        return self.cut.wall(label)


class StraightAxis:
    """The axis of a straight blade with no offsets: ``s = z``."""

    def arc_length(self, z):
        return np.atleast_1d(np.asarray(z, float))

    def z_at(self, s):
        return np.atleast_1d(np.asarray(s, float))

    def point(self, z):
        z = np.atleast_1d(np.asarray(z, float))
        return np.column_stack([np.zeros_like(z), np.zeros_like(z), z])


def stand_in_probe(geo, kappa=(0.0, 0.0, 0.0), basis_turn=0.0, calls=None):
    """``probe(s, plane)`` of a straight blade: the builder's cut at ``z = s``, the frame its
    twist (nose up is a turn by ``-t`` about ``+z``), and ``kappa`` as given."""

    def probe(s, plane):
        if calls is not None:
            calls.append((s, plane))
        tau = np.radians(geo.interpolate(float(s))[1])
        # rows are the frame's axes in the kernel's Cartesian order
        frame = _rz(-tau).T
        basis = _rz(basis_turn).T if plane == "normal" else np.eye(3)
        return Jet(float(s), plane, Placement(np.array([0.0, 0.0, s]), frame, np.asarray(kappa, float), basis),
                   geo.section_at(float(s)))

    return probe


TWISTED = [Station(0.0, 1.0, AF, twist=10.0, pitch_axis=0.3), Station(5.0, 1.0, AF, twist=0.0, pitch_axis=0.3)]


def test_jet_path_matches_the_cut_path_on_a_straight_twisted_blade(tmp_path):
    """The jet's twist rate (``kappa[2]``, per metre of arc) is the cut path's ``k_x0``, and
    its sections are the cut's."""
    geo = geometry(TWISTED)
    rate = np.radians(2.0)              # nose-up twist falls 2 degrees per metre
    cut = blade_beam_job(str(tmp_path / "cut"), geo, LAMS, 5)
    calls = []
    jet = blade_beam_job(str(tmp_path / "jet"), geo, LAMS, 5, probe=stand_in_probe(geo, (0.0, 0.0, rate), calls=calls),
                         axis=StraightAxis())
    np.testing.assert_allclose(jet.pretwist, cut.pretwist, rtol=1e-12)
    np.testing.assert_allclose(jet.curvature, np.column_stack([cut.pretwist, np.zeros((5, 2))]), atol=1e-15)
    np.testing.assert_allclose(jet.s, [0, 1, 2, 3, 4, 5])
    np.testing.assert_allclose(jet.nodes, cut.nodes, atol=1e-15)
    np.testing.assert_allclose(jet.z_cut, cut.z_cut)
    assert len(jet.jets) == 5 and not np.any(jet.section_twist)
    # one jet per element middle, then two per element for the taper
    assert calls[:5] == [(m, "z") for m in (0.5, 1.5, 2.5, 3.5, 4.5)]
    np.testing.assert_allclose(parse_precurvature(os.path.join(jet.job_dir, "precurvature.txt"), np.arange(5)),
                               parse_precurvature(os.path.join(cut.job_dir, "precurvature.txt"), np.arange(5)),
                               rtol=1e-12)
    for name in ("section_geometry.txt", "laminate.txt", "element.txt", "section_taper.txt"):
        with open(os.path.join(cut.job_dir, name), encoding="utf-8") as a, \
                open(os.path.join(jet.job_dir, name), encoding="utf-8") as b:
            assert a.read() == b.read(), name


def test_bending_curvature_in_element_axes(tmp_path):
    """The Darboux vector about the chord (``d1``) bends the beam flapwise, about its own
    ``y``; about ``d2`` it bends it edgewise, about ``z``."""
    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(4.0, 1.0, AF, pitch_axis=0.3)])
    job = blade_beam_job(str(tmp_path / "bent"), geo, LAMS, 4, probe=stand_in_probe(geo, (0.05, -0.02, 0.0)),
                         axis=StraightAxis(), taper=False)
    np.testing.assert_allclose(job.curvature, [[0.0, 0.05, -0.02]] * 4, atol=1e-15)
    k = parse_precurvature(os.path.join(job.job_dir, "precurvature.txt"), np.arange(4))
    np.testing.assert_allclose(k, job.curvature, rtol=0, atol=0)
    # the arc turns the beam's axis as the Darboux vector says: d x / ds = omega x x
    arc = arc_geometry(job.nodes[0], job.nodes[1], k[0])
    omega = blade_to_job([0.05, -0.02, 0.0])
    dxds = (arc.R1[:, 0] - arc.R0[:, 0]) / arc.length
    np.testing.assert_allclose(dxds, np.cross(omega, arc.R_mid[:, 0]), atol=1e-4)  # a centred difference
    flat = blade_beam_job(str(tmp_path / "flat"), geo, LAMS, 4, probe=stand_in_probe(geo, (0.05, -0.02, 0.0)),
                          axis=StraightAxis(), taper=False, initial_curvature=False)
    assert not os.path.exists(os.path.join(flat.job_dir, "precurvature.txt"))


def test_normal_plane_turns_the_element_onto_the_plane_basis(tmp_path):
    """On the normal plane the section's coordinates run along the basis ``u1, u2``; the
    element's ``[twist]`` column turns its ``y`` onto ``u1``."""
    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(4.0, 1.0, AF, pitch_axis=0.3)])
    turn = np.radians(3.0)
    job = blade_beam_job(str(tmp_path / "normal"), geo, LAMS, 2, probe=stand_in_probe(geo, basis_turn=turn),
                         axis=StraightAxis(), plane="normal", taper=False)
    np.testing.assert_allclose(job.section_twist, 3.0, rtol=1e-12)
    R = straight_frame(job.nodes[0], job.nodes[1], job.section_twist[0])
    np.testing.assert_allclose(job_to_blade(R[:, 1]), _rz(turn)[:, 0], atol=1e-12)
    with open(os.path.join(job.job_dir, "element.txt"), encoding="utf-8") as f:
        rows = f.read().splitlines()
    assert rows[1].endswith("[twist]") and float(rows[2].split()[-1]) == pytest.approx(3.0)


def test_breaks_and_z_nodes_are_span_positions(tmp_path):
    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(4.0, 1.0, AF, pitch_axis=0.3)])
    probe = stand_in_probe(geo)
    job = blade_beam_job(str(tmp_path / "b"), geo, LAMS, 4, probe=probe, axis=StraightAxis(), breaks=[1.5, 9.0],
                         taper=False)
    np.testing.assert_allclose(job.s, [0, 1, 1.5, 2, 3, 4])
    job = blade_beam_job(str(tmp_path / "zn"), geo, LAMS, probe=probe, axis=StraightAxis(), z_nodes=[0.0, 1.0, 4.0],
                         taper=False)
    np.testing.assert_allclose(job.z, [0, 1, 4])


def test_jet_refusals(tmp_path):
    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(1.0, 1.0, AF, pitch_axis=0.3)])
    probe = stand_in_probe(geo)
    with pytest.raises(ValueError, match="needs axis"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 1, probe=probe)
    with pytest.raises(ValueError, match="give probe"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 1, plane="normal")
    with pytest.raises(ValueError, match="plane must be"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 1, probe=probe, axis=StraightAxis(), plane="oblique")
    with pytest.raises(ValueError, match="use plane='z'"):
        blade_beam_job(str(tmp_path / "x"), geo, LAMS, 1, kind="2d", probe=probe, axis=StraightAxis(), plane="normal")


# -- the kernel's own section probe --------------------------------------------------------


def _kernel_probe():
    blade = pytest.importorskip("implicit_geometry_kernel.blade")
    if not hasattr(blade, "probe"):
        pytest.skip("the pinned kernel has no section probe yet (kernel plan CR7s)")
    return blade


def _from_field(geo):
    blade = _kernel_probe()
    return {"probe": functools.partial(blade.probe, blade.BladeField(geo)), "axis": blade.reference_axis(geo)}


@pytest.mark.slow
def test_kernel_jets_on_the_tapered_twisted_wing(tmp_path):
    """On a straight axis the field's jets give the cut path's beam: the tip within 1 % of
    it (the taper reads the jet's normal rates, the cut path differences two cuts), and the
    shell's edgewise tip within the cut path's 1 %."""
    geo = geometry(WINGS["tapered"])
    tips = {}
    for name, kw in (("cut", {}), ("jet", _from_field(geo))):
        job = blade_beam_job(str(tmp_path / name), geo, LAMS, 8, loads={6.0: blade_to_job([1000.0, 0, 0, 0, 0, 0])},
                             **kw)
        tips[name] = job_to_blade(run(job, tmp_path)[-1, :6])
    np.testing.assert_allclose(tips["jet"][:3], tips["cut"][:3], rtol=1e-2, atol=1e-2 * abs(tips["cut"][0]))
    assert tips["jet"][0] == pytest.approx(SHELL_TIP["tapered"]["edge"][0], rel=0.01)
    assert not np.any(job.curvature[:, 1:])
    assert all(j.provenance.source == "field" for j in job.jets)


@pytest.mark.slow
@pytest.mark.parametrize("plane", ["z", "normal"])
def test_kernel_jets_on_a_prebent_blade(plane, tmp_path):
    """On a curved axis each element is the arc of the jet's curvature: its ends leave the
    nodes along the axis's tangent (a chain of chords misses it by half an element's turn)."""
    zs = np.linspace(0.0, 6.0, 25)
    st = [Station(float(z), 1.2 - 0.4 * z / 6, AF, twist=10.0 * (1 - z / 6), pitch_axis=0.3,
                  offset=(0.02 * z * z / 6, 0.15 * z * z / 6)) for z in zs]
    geo = geometry(st, span_interp="pchip")
    kw = _from_field(geo)
    axis = kw["axis"]
    job = blade_beam_job(str(tmp_path / plane), geo, LAMS, 6, plane=plane, loads={6.0: blade_to_job([0, 1000.0, 0, 0, 0, 0])},
                         **kw)
    # prebend y'' = 0.05 1/m bends the beam about its own y, towards +Z (flapwise)
    assert np.all(job.curvature[:, 1] < -0.04)
    worst = chord = 0.0
    for e in range(job.n_elements):
        arc = arc_geometry(job.nodes[e], job.nodes[e + 1], job.curvature[e], job.section_twist[e])
        for R, z in ((arc.R0, job.z[e]), (arc.R1, job.z[e + 1])):
            tangent = blade_to_job(np.asarray(axis.tangent(z), float).reshape(3))
            worst = max(worst, float(np.linalg.norm(R[:, 0] - tangent)))
            chord = max(chord, float(np.linalg.norm(straight_frame(job.nodes[e], job.nodes[e + 1])[:, 0] - tangent)))
    assert worst < 1e-3 < 0.01 < chord
    if plane == "normal":
        assert np.any(job.section_twist != 0.0)
    assert run(job, tmp_path)[-1, 2] > 0.0


def test_kernel_taper_reads_the_jet_rates(tmp_path):
    """The taper comes from ``jet.rates()``, one probe per element; a prismatic wing has none."""
    geo = geometry([Station(0.0, 1.0, AF, pitch_axis=0.3), Station(4.0, 1.0, AF, pitch_axis=0.3)])
    kw = _from_field(geo)
    probe, calls = kw.pop("probe"), []

    def counted(s, pl):
        calls.append(s)
        return probe(s, pl)

    job = blade_beam_job(str(tmp_path / "rates"), geo, LAMS, 3, probe=counted, **kw)
    assert len(calls) == 3
    for taper in job.tapers.values():
        np.testing.assert_allclose(taper.coupling, 0.0, atol=1e-3)


@pytest.mark.slow
def test_kernel_taper_on_the_tapered_twisted_wing(tmp_path):
    """The jet's normal rates (junctions from both walls' normals) put the tip within 0.3 %
    (flap) and 0.2 % (edge) of the shell; the difference of two cuts is 0.5 % and 0.7 % off."""
    geo = geometry(WINGS["tapered"])
    kw = _from_field(geo)
    for case, k, tol in (("flap", 1, 0.003), ("edge", 0, 0.002)):
        F = [0, 1000.0, 0, 0, 0, 0] if case == "flap" else [1000.0, 0, 0, 0, 0, 0]
        job = blade_beam_job(str(tmp_path / case), geo, LAMS, 8, loads={6.0: blade_to_job(F)}, **kw)
        tip = job_to_blade(run(job, tmp_path)[-1, :6])
        assert tip[k] == pytest.approx(SHELL_TIP["tapered"][case][k], rel=tol), case
