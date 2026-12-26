"""1d-fem's section job input (``pre_processing/section_job.py``) and its section provider seam."""

import pytest

from onedfem.sections import (
    DEFAULT_SECTION_PROVIDER,
    SectionProviderError,
    check_section_provider,
    section_import,
    section_provider,
    set_section_provider,
)

E, NU = 70e9, 0.3
G = E / (2 * (1 + NU))


def test_default_provider_has_everything_1d_fem_uses():
    assert section_provider().__name__ == DEFAULT_SECTION_PROVIDER
    assert check_section_provider() == []


def test_a_missing_provider_is_reported():
    set_section_provider("no_such_section_package")
    try:
        with pytest.raises(SectionProviderError, match="no_such_section_package"):
            section_import("thin_walled.laminate", "WallLaminate")
    finally:
        set_section_provider(None)
    assert section_provider().__name__ == DEFAULT_SECTION_PROVIDER


def test_another_provider_plugs_in():
    import types

    import anisotropic_section_model

    wrapper = types.ModuleType("wrapped_sections")
    wrapper.__name__ = anisotropic_section_model.__name__  # same modules, different object
    set_section_provider(wrapper)
    try:
        assert section_provider() is wrapper
        assert section_import("ply_failure", "CRITERIA") == ("max_stress", "tsai_wu", "hashin", "puck")
    finally:
        set_section_provider(None)


def test_section_analyses_from_files(tmp_path):
    from onedfem.pre_processing.section_job import section_analyses_from_files

    (tmp_path / "laminate.txt").write_text(
        "[Ply_Material]\n[material_id] [E1] [E2] [G12] [nu12] [G13] [G23]\n"
        f"1 {E} {E} {G} {NU} {G} {G}\n"
        "[Laminate]\n[laminate_id] [ply] [material_id] [angle_deg] [thickness]\n1 1 1 0.0 0.002\n",
        encoding="utf-8",
    )
    (tmp_path / "section_geometry.txt").write_text(
        "[Section_Point]\n[section_id] [point_id] [y] [z]\n"
        "1 1 -0.2 -0.1\n1 2 0.2 -0.1\n1 3 0.2 0.1\n1 4 -0.2 0.1\n"
        "[Section_Wall]\n[section_id] [wall_id] [point_start] [point_end] [laminate_id]\n"
        "1 1 1 2 1\n1 2 2 3 1\n1 3 3 4 1\n1 4 4 1 1\n",
        encoding="utf-8",
    )
    out = section_analyses_from_files(str(tmp_path / "laminate.txt"), str(tmp_path / "section_geometry.txt"), hoop="free")
    K = out[1].stiffness
    assert K[0, 0] == pytest.approx(E * 1.2 * 0.002, rel=1e-10)


def _box(tmp_path, extra=""):
    """A two-wall-thickness box: caps of 20 mm on webs of 4 mm."""
    (tmp_path / "laminate.txt").write_text(
        "[Ply_Material]\n[material_id] [E1] [E2] [G12] [nu12] [G13] [G23] [rho]\n"
        f"1 {E} {E} {G} {NU} {G} {G} 2700.0\n"
        "[Laminate]\n[laminate_id] [ply] [material_id] [angle_deg] [thickness]\n1 1 1 0.0 0.020\n2 1 1 0.0 0.004\n",
        encoding="utf-8",
    )
    (tmp_path / "section_geometry.txt").write_text(
        "[Section_Point]\n[section_id] [point_id] [y] [z]\n"
        "1 1 -0.2 -0.1\n1 2 0.2 -0.1\n1 3 0.2 0.1\n1 4 -0.2 0.1\n1 5 -0.3 -0.1\n1 6 0.3 -0.1\n1 7 0.3 0.1\n1 8 -0.3 0.1\n"
        "[Section_Wall]\n[section_id] [wall_id] [point_start] [point_end] [laminate_id]\n"
        "1 1 5 1 1\n1 2 1 2 1\n1 3 2 6 1\n1 4 7 3 1\n1 5 3 4 1\n1 6 4 8 1\n1 7 1 4 2\n1 8 2 3 2\n" + extra,
        encoding="utf-8",
    )
    return str(tmp_path / "laminate.txt"), str(tmp_path / "section_geometry.txt")


def test_section_junctions_block_ends_the_webs_at_the_caps(tmp_path):
    """``faces`` leaves out the 10 mm of each web end that lies inside a cap."""
    from onedfem.pre_processing.section_job import section_analyses_from_files

    points = section_analyses_from_files(*_box(tmp_path))[1]
    faces = section_analyses_from_files(*_box(tmp_path, "[Section_Junctions]\n[section_id] [junctions]\n1 faces\n"))[1]
    assert (points.junctions, faces.junctions) == ("points", "faces")
    assert points.stiffness[0, 0] == pytest.approx(E * (2 * 0.6 * 0.020 + 2 * 0.200 * 0.004), rel=1e-6)
    assert faces.stiffness[0, 0] == pytest.approx(E * (2 * 0.6 * 0.020 + 2 * 0.180 * 0.004), rel=1e-6)


def test_gbt_rows_keep_the_junctions_of_their_section(tmp_path):
    """A GBT row analyses its section again with a restrained hoop: with ``faces`` kept, or
    refused by a section model that cannot, never quietly with ``points``."""
    from onedfem.pre_processing.section_job import _restrained, section_analyses_from_files

    faces = section_analyses_from_files(*_box(tmp_path, "[Section_Junctions]\n[section_id] [junctions]\n1 faces\n"))[1]
    try:
        again = _restrained(faces)
    except NotImplementedError as exc:
        assert "faces" in str(exc)
    else:
        assert (again.hoop, again.junctions) == ("restrained", "faces")


@pytest.mark.parametrize("rows, match", [("1 edges\n", "must be one of"), ("1 faces\n1 points\n", "twice"),
                                         ("1\n", "expected 2 columns"), ("4 faces\n", "not thin-walled sections")])
def test_section_junctions_refusals(tmp_path, rows, match):
    from onedfem.pre_processing.section_job import section_analyses_from_files

    with pytest.raises(ValueError, match=match):
        section_analyses_from_files(*_box(tmp_path, "[Section_Junctions]\n[section_id] [junctions]\n" + rows))
