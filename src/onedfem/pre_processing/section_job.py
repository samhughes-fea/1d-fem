# onedfem/pre_processing/section_job.py
"""Build section analyses from a job's ``laminate.txt`` and ``section_geometry.txt`` (thin-walled)
and ``section_mesh_2d.txt`` (sections meshed in 2D)."""

from __future__ import annotations

import dataclasses
import logging
from typing import Dict

import numpy as np

from onedfem.pre_processing.parsing import (
    parse_laminate_file,
    parse_laminate_fixed_surfaces,
    parse_section_geometry_file,
    parse_section_junctions,
    parse_section_mesh,
    parse_section_mesh_2d_block,
    SECTION_LOAD_FILE,
    parse_section_load_file,
    THERMAL_LOAD_FILE,
    parse_thermal_load_file,
)
from onedfem.pre_processing.off_line_walls import warn_off_line_gbt
from onedfem.pre_processing.section_loads import SECTION_LOAD_KEY, section_loads_per_element
from onedfem.pre_processing.thermal_loads import (
    THERMAL_KEY,
    check_material_ids,
    thermal_loads_per_element,
)
from onedfem.sections import SectionProviderError, section_import, section_module

log = logging.getLogger(__name__)


def _junction_option(kind: str) -> dict:
    """``ThinWalledSectionAnalysis``'s ``junctions`` keyword. The default is left out, so a section
    provider without the option still builds every section that does not ask for it."""
    return {} if kind == "points" else {"junctions": kind}


def _restrained(analysis):
    """``analysis`` with ``hoop="restrained"``, as GBT rows need it, its other options kept."""
    if analysis.hoop == "restrained":
        return analysis
    ThinWalledSectionAnalysis = section_import("thin_walled", "ThinWalledSectionAnalysis")
    return ThinWalledSectionAnalysis(analysis.section, analysis.laminates, hoop="restrained", n_sub=analysis.n_sub,
                                     **_junction_option(getattr(analysis, "junctions", "points")))


def section_analyses_from_files(
    laminate_path: str, geometry_path: str, hoop: str = "deformable", n_sub: int = 1
) -> Dict[int, ThinWalledSectionAnalysis]:
    """Return ``{section_id: ThinWalledSectionAnalysis}`` for every section in the files.

    ``n_sub`` is the default wall subdivision; a ``[Section_Mesh]`` block overrides it per section.
    A ``[Section_Junctions]`` block sets where a section's walls end (``junctions``).
    With ``geometric_stiffness`` (buckling and P-delta jobs) the mode bases of mode-basis
    rows carry the provider's geometric tensor (``mode_basis_geometric_tensor``, contract
    3.19), which the element's geometric stiffness contracts with its own strains (R23 §6).
    It costs ``2n`` prestress assemblies over the 2D mesh, so other jobs leave it out.

    Sections listed in a ``[Section_Mesh_2D]`` block are left out (``solid_analyses_from_geometry``).
    """
    ThinWalledSectionAnalysis = section_import("thin_walled", "ThinWalledSectionAnalysis")
    laminates = parse_laminate_file(laminate_path)
    sections = parse_section_geometry_file(geometry_path, laminates.keys())
    mesh = parse_section_mesh(geometry_path)
    two_d = parse_section_mesh_2d_block(geometry_path)
    junctions = parse_section_junctions(geometry_path)
    unknown = sorted(set(junctions) - (set(sections) - set(two_d)))
    if unknown:
        raise ValueError(f"[Section_Junctions] names sections {unknown} that are not thin-walled sections of "
                         "section_geometry.txt")
    return {
        sid: ThinWalledSectionAnalysis(sec, laminates, hoop=hoop, n_sub=mesh.get(sid, n_sub),
                                       **_junction_option(junctions.get(sid, "points")))
        for sid, sec in sections.items()
        if sid not in two_d
    }


def solid_analyses_from_geometry(laminate_path: str, geometry_path: str, expansions=None
                                 ) -> Dict[int, "SolidSectionAnalysis"]:
    """Return ``{section_id: SolidSectionAnalysis}`` for the sections of the ``[Section_Mesh_2D]``
    block of ``section_geometry.txt`` (empty without it).

    Each is meshed in 2D from its walls and ``laminate.txt`` (``SectionMesh.from_thin_walled``),
    so its mesh carries ply tags and the node velocities of every ply thickness: such sections
    take ply-angle and ply-thickness sensitivities. ``expansions`` as ``solid_analyses_from_files``.
    """
    two_d = parse_section_mesh_2d_block(geometry_path)
    if not two_d:
        return {}
    SectionMesh = section_import("solid", "SectionMesh")
    SolidSectionAnalysis = section_import("solid", "SolidSectionAnalysis")
    laminates = parse_laminate_file(laminate_path)
    sections = parse_section_geometry_file(geometry_path, laminates.keys())
    unknown = sorted(set(two_d) - set(sections))
    if unknown:
        raise ValueError(f"[Section_Mesh_2D] names sections {unknown} that section_geometry.txt does not define")
    kw = {"materials": _expanding_ply_materials(laminate_path, expansions)} if expansions else {}
    held = parse_laminate_fixed_surfaces(laminate_path)
    if held:                                                 # what the node velocities keep in place (contract 3.24)
        kw["fixed_surfaces"] = held
    out = {}
    for sid, (along, rows_per_ply) in two_d.items():
        mesh = SectionMesh.from_thin_walled(sections[sid], laminates, elements_along=along,
                                            rows_per_ply=rows_per_ply, **kw)
        mesh.section_id = sid
        out[sid] = SolidSectionAnalysis(mesh)
    return out


def solid_tapers(rows_2d, tapers, solid) -> Dict[int, "SectionTaper"]:
    """``{element_id: SectionTaper}`` of the ``[Section_Taper_2D]`` rows of ``section_taper.txt``.

    ``rows_2d`` is ``{element_id: (section_start, section_end, distance)}``, ``tapers`` the
    ``[Section_Taper]`` rows (an element takes one or the other) and ``solid`` the job's 2D
    sections. Each coupling is the provider's ``solid_section_taper`` of the two meshes, made
    once per row value.
    """
    if not rows_2d:
        return {}
    both = sorted(set(rows_2d) & set(tapers))
    if both:
        raise ValueError(f"section_taper.txt gives elements {both} rows in both [Section_Taper] and [Section_Taper_2D]")
    named = {s for a, b, _ in rows_2d.values() for s in (a, b)}
    not_2d = sorted(named - set(solid))
    if not_2d:
        raise ValueError(f"[Section_Taper_2D] names sections {not_2d} that are not meshed in 2D ([Section_Mesh_2D] "
                         "in section_geometry.txt or section_mesh_2d.txt)")
    solid_section_taper = section_import("solid", "solid_section_taper")
    made = {}
    out = {}
    for e, (a, b, d) in rows_2d.items():
        if (a, b, d) not in made:
            try:
                made[a, b, d] = solid_section_taper(solid[a].mesh, solid[b].mesh, d)
            except ValueError as exc:
                raise ValueError(f"[Section_Taper_2D] element {e}: sections {a} and {b}: {exc}") from exc
        out[e] = made[a, b, d]
    return out


def _gbt_taper_rows(taper_path: str) -> dict:
    from onedfem.pre_processing.parsing import parse_section_taper_gbt

    return parse_section_taper_gbt(taper_path)


def _cell_modes_kw(cells: bool) -> dict:
    """The provider's keyword for cell shear-flow modes (contract 3.26), only where they are asked for,
    so that an older provider still builds every other section."""
    if not cells:
        return {}
    if tuple(section_module("section_analysis").SECTION_API_VERSION) < (3, 26):
        raise ValueError("[cell_modes] in element_section.txt needs a section provider with contract 3.26 "
                         "(cell shear-flow modes)")
    return {"gbt_cell_modes": True}


def gbt_taper_sections(rows, assignment, modes_of, shear_of, analyses, cells_of=None) -> Dict[int, "SectionAnalysis"]:
    """``{element_id: SectionAnalysis}`` of the ``[Section_Taper_GBT]`` rows of ``section_taper.txt``.

    ``rows`` is ``{element_id: ((m2, m1, p1, p2), step)}`` (``parse_section_taper_gbt``),
    ``modes_of`` and ``shear_of`` the modes each section is built with and ``analyses`` the job's
    thin-walled sections. Each is the provider's ``SectionAnalysis.from_thin_walled`` with the
    four neighbours (contract 3.21), made once per section and row value. The neighbours are
    analysed as the GBT sections are (``hoop="restrained"``). ``cells_of`` names the sections
    that carry cell shear-flow modes (``{section_id: bool}``, contract 3.26).
    """
    named = {s for near, _ in rows.values() for s in near}
    unknown = sorted(named - set(analyses))
    if unknown:
        raise ValueError(f"[Section_Taper_GBT] names sections {unknown} that are not thin-walled sections of "
                         "section_geometry.txt")
    SectionAnalysis = section_import("section_analysis", "SectionAnalysis")
    at = {sid: _restrained(analyses[sid]) for sid in named | {assignment[e] for e in rows}}
    made: dict = {}
    out = {}
    for e, (near, step) in rows.items():
        sid = assignment[e]
        key = (sid, near, step)
        if key not in made:
            warn_off_line_gbt(at[sid], sid, modes_of[sid])
            try:
                made[key] = SectionAnalysis.from_thin_walled(
                    at[sid], sid, gbt_modes=modes_of[sid], gbt_shear_modes=shear_of[sid], gbt=True,
                    gbt_neighbours=[at[s] for s in near], gbt_step=step,
                    **_cell_modes_kw(bool(cells_of and cells_of.get(sid))))
            except ValueError as exc:
                raise ValueError(f"[Section_Taper_GBT] element {e}: sections {near[0]}, {near[1]}, {sid}, {near[2]} "
                                 f"and {near[3]}: {exc}") from exc
        out[e] = made[key]
    return out


def _expanding_ply_materials(laminate_path: str, expansions) -> dict:
    """``{ply material: SolidMaterial}`` with the expansion coefficients of ``expansions``. Laminates
    know their plies by material, not by id, so equal materials need equal coefficients."""
    from onedfem.pre_processing.parsing import material_key, parse_ply_material_file

    SolidMaterial = section_import("solid", "SolidMaterial")
    seen: dict = {}
    out = {}
    for mid, m in parse_ply_material_file(laminate_path).items():
        h = expansions.get(mid)
        first = seen.setdefault(material_key(m), (mid, h))
        if first[1] != h:
            raise ValueError(f"materials {first[0]} and {mid} of laminate.txt have the same constants but different "
                             "rows in [Material_Expansion], so a ply cannot tell them apart")
        out[m] = dataclasses.replace(SolidMaterial.from_ply(m), hygrothermal=h)
    return out


def solid_analyses_from_files(mesh_path: str, laminate_path=None, expansions=None
                              ) -> Dict[int, "SolidSectionAnalysis"]:
    """Return ``{section_id: SolidSectionAnalysis}`` for every section in ``section_mesh_2d.txt``.

    Material ids not in its ``[Solid_Material]`` block come from the ``[Ply_Material]`` block of
    ``laminate.txt`` (``SolidMaterial.from_ply``). ``expansions`` (``{material_id:
    HygrothermalProperties}``, ``thermal_load.txt``) gives materials their expansion coefficients.
    """
    from onedfem.pre_processing.parsing import parse_ply_material_file
    SolidMaterial = section_import("solid", "SolidMaterial")
    parse_section_mesh_2d = section_import("solid", "parse_section_mesh_2d")
    SolidSectionAnalysis = section_import("solid", "SolidSectionAnalysis")

    mats = {}
    if laminate_path is not None:
        mats = {mid: SolidMaterial.from_ply(m) for mid, m in parse_ply_material_file(laminate_path).items()}
    meshes = parse_section_mesh_2d(mesh_path, mats)
    for mesh in meshes.values():
        if expansions:
            mesh.materials = {mid: dataclasses.replace(m, hygrothermal=expansions[mid]) if mid in expansions else m
                              for mid, m in mesh.materials.items()}
    return {sid: SolidSectionAnalysis(mesh) for sid, mesh in meshes.items()}


LAMINATE_FILE = "laminate.txt"
SECTION_MESH_2D_FILE = "section_mesh_2d.txt"
SOLID_KEY = "solid_analysis_per_element"
#: each element's ``SectionTaper`` (``None`` where it has none): the layup sensitivities of a
#: tapered 2D section differentiate its coupling through the two meshes it keeps
TAPER_KEY = "section_taper_per_element"
#: whether each element's GBT section changes shape along it (``[Section_Taper_GBT]``)
GBT_TAPER_KEY = "gbt_taper_per_element"
SECTION_GEOMETRY_FILE = "section_geometry.txt"
ELEMENT_SECTION_FILE = "element_section.txt"
WALL_LOAD_FILE = "wall_load.txt"
SECTION_TAPER_FILE = "section_taper.txt"
#: ``{element index: {"R", "transform", "match", "reference"}}`` of the mode-basis sections
#: that ``align_mode_basis_sections`` compared with a neighbour's
MODE_BASIS_ALIGNMENT_KEY = "mode_basis_alignment"
SECTION_ANALYSIS_KEY = "section_analysis_per_element"
THIN_WALLED_KEY = "thin_walled_analysis_per_element"



#: per element, the warping amplitudes its GBT element holds at zero: one column per Saint-Venant
#: field its section was padded with (``pad_gbt_warping``), over the element's warping fields,
#: or ``None``; absent when no section was padded
GBT_NULL_WARPING_KEY = "gbt_null_warping_per_element"


def pad_gbt_warping(sa, n_sv: int):
    """``sa`` with ``n_sv`` Saint-Venant warping fields: those it has, then fields that are zero.

    A section whose torsional warping vanishes (a circular tube) carries one Saint-Venant field
    fewer than a section next to it along the beam (``gbt_sv_modes`` 2 against 3). The GBT
    elements of a node share its warping and mode amplitudes slot by slot, so both sections
    need the same fields in the same places. A padded field displaces nothing: its rows of the
    stiffness, the mass, the second-order and Brazier terms and the moments are zero. Its
    amplitude multiplies the neighbour's field at the shared node, and the warping there is
    continuous only if it is zero: the element holds it at its nodes (``null_warping_vectors``).
    The padded fields come after the section's own Saint-Venant fields and before its
    shear-lag modes.
    """
    import dataclasses

    own = int(sa.gbt_sv_modes)
    k = int(n_sv) - own
    if k < 0:
        raise ValueError(f"the section has {own} Saint-Venant warping fields, more than the {n_sv} asked for")
    if k == 0:
        return sa
    Pt = own + int(sa.gbt_shear_modes)
    strain_at, field_at = [6 + own] * k + [6 + Pt + own] * k, [6 + own] * k

    def pad(A, places, axes):
        for axis in axes:
            A = np.insert(A, places, 0.0, axis=axis)
        return A

    K = pad(np.asarray(sa.gbt_stiffness, dtype=float), strain_at, (0, 1))
    kw = {"gbt_stiffness": K, "gbt_mass": pad(np.asarray(sa.gbt_mass, dtype=float), field_at, (0, 1)),
          "gbt_sv_modes": own + k}
    if sa.gbt_moments is not None:
        kw["gbt_moments"] = pad(np.asarray(sa.gbt_moments, dtype=float), field_at, (0,))
    if sa.gbt_geometric is not None:
        kw["gbt_geometric"] = tuple(pad(np.asarray(T, dtype=float), strain_at, (2,)) for T in sa.gbt_geometric)
    if getattr(sa, "gbt_brazier", None) is not None:
        Tb, Qb = sa.gbt_brazier
        kw["gbt_brazier"] = (pad(np.asarray(Tb, dtype=float), strain_at, (2,)), Qb)
    for name, places, axes in (("gbt_stiffness_rate", strain_at, (0, 1)), ("gbt_mass_rate", field_at, (0, 1))):
        if getattr(sa, name, None) is not None:
            kw[name] = pad(np.asarray(getattr(sa, name), dtype=float), places, axes)
    return dataclasses.replace(sa, **kw)


def pad_gbt_sections(per_element, gbt_elements):
    """Give every GBT section of a job the same number of Saint-Venant warping fields, the
    largest any of them has (``pad_gbt_warping``). Returns the sections and, per element, the
    number of fields added (``None`` when no section needed any)."""
    use = [bool(g) and sa is not None and getattr(sa, "gbt_stiffness", None) is not None
           for sa, g in zip(per_element, gbt_elements)]
    counts = {int(sa.gbt_sv_modes) for sa, u in zip(per_element, use) if u}
    if len(counts) < 2:
        return tuple(per_element), None
    most, padded = max(counts), {}
    out, added = [], []
    for sa, u in zip(per_element, use):
        k = most - int(sa.gbt_sv_modes) if u else 0
        if k and id(sa) not in padded:
            padded[id(sa)] = pad_gbt_warping(sa, most)
        out.append(padded[id(sa)] if k else sa)
        added.append(k)
    log.info("GBT sections of %d elements have fewer Saint-Venant warping fields than their neighbours "
             "(a circular section has no torsional warping); padded to %d", sum(1 for k in added if k), most)
    return tuple(out), tuple(added)


def null_warping_vectors(unpadded, added, align):
    """Per element, the combinations of its warping amplitudes that are the amplitudes of its
    padded fields (one column each), or ``None``. ``unpadded`` are the sections before
    ``pad_gbt_sections``, ``added`` the numbers of fields it added and ``align`` the turns of
    ``align_gbt_sections``: a turn ``Rw`` makes the old amplitudes ``Rw^T`` times the new, so a
    padded field's amplitude is the column of ``Rw`` at its place times the new amplitudes."""
    out = []
    for k, (sa, n) in enumerate(zip(unpadded, added)):
        if not n:
            out.append(None)
            continue
        own, shear = int(sa.gbt_sv_modes), int(sa.gbt_shear_modes)
        V = np.zeros((own + n + shear, n))
        V[own + np.arange(n), np.arange(n)] = 1.0
        if k in align:
            V = np.asarray(align[k]["Rw"], dtype=float) @ V
        out.append(V / np.linalg.norm(V, axis=0))
    return tuple(out)


def align_gbt_sections(per_element, connectivity, gbt_elements=None):
    """Turn the GBT bases of each element's section to its neighbour's.

    ``per_element`` holds each element's ``SectionAnalysis`` (or ``None``), in the provider's
    frame, ``connectivity`` its two nodes. Elements are visited in order; each is aligned
    (``gbt_alignment.align_gbt_pair``) to an earlier visited element sharing a node whose
    section differs, or shares the (turned) section of a neighbour that has the same one.
    Returns the aligned sections and, per element whose bases were turned,
    ``{"Rw", "Rm", "match", "reference"}``. The walk is 1d-fem's (contract 2.0); the
    provider only turns one section to another.
    """
    align_gbt_pair, gbt_signature = section_import("gbt_alignment", "align_gbt_pair", "gbt_signature")
    MIN_MATCH = getattr(section_module("gbt_alignment"), "MIN_MATCH", 0.9)

    conn = np.asarray(connectivity, dtype=np.int64).reshape(-1, 2)
    use = [sa is not None and getattr(sa, "gbt_stiffness", None) is not None for sa in per_element]
    if gbt_elements is not None:
        use = [u and bool(g) for u, g in zip(use, gbt_elements)]
    out = list(per_element)
    info = {}
    at_node = {}
    sig_cache = {}

    def blocks(sa):
        return sa.gbt_sv_modes + sa.gbt_shear_modes, sa.gbt_modes

    def sig(i):
        if i not in sig_cache:
            sig_cache[i] = gbt_signature(out[i])
        return sig_cache[i]

    for e in range(len(per_element)):
        if use[e]:
            nb = [f for nd in conn[e] for f in at_node.get(int(nd), []) if use[f]]
            same = next((f for f in nb if per_element[f] is per_element[e]), None)
            ref = next((f for f in nb if per_element[f] is not per_element[e]), None)
            if same is not None:                     # the same section: the same (turned) basis
                out[e] = out[same]
                if same in info:
                    info[e] = dict(info[same])
            elif ref is not None and blocks(out[ref]) == blocks(out[e]):
                turned, pair = align_gbt_pair(out[ref], out[e], (sig(ref), sig(e)))
                if pair["match"] < MIN_MATCH:
                    log.warning("GBT bases of element %d do not continue those of element %d", e, ref)
                if turned is not out[e]:
                    out[e] = turned
                    sig_cache.pop(e, None)
                info[e] = {**pair, "reference": ref}
        for nd in conn[e]:
            at_node.setdefault(int(nd), []).append(e)
    return tuple(out), info

def align_mode_basis_sections(per_element, connectivity, mode_basis_elements=None):
    """Turn the mode basis of each element's section to continue its neighbour's (R23, E3d).

    ``per_element`` holds each element's ``SectionAnalysis`` (or ``None``), in the provider's
    frame, ``connectivity`` its two nodes. Neighbouring elements share the amplitudes ``q``
    at their node, so the ``k``-th field of one section has to be the continuation of the
    ``k``-th field of the next. Elements are visited in order; each is turned
    (``mode_basis_alignment.align_mode_basis``, contract 3.20) to an earlier visited element
    sharing a node whose section differs, or shares the (turned) section of a neighbour that
    has the same one. A turn changes a section's basis, not its span, so each element's own
    model is unchanged. Returns the aligned sections and, per element whose section was
    compared, ``{"R", "transform", "match", "reference"}``. The walk is 1d-fem's; the provider
    only turns one section to another.
    """
    conn = np.asarray(connectivity, dtype=np.int64).reshape(-1, 2)
    use = [sa is not None and getattr(sa, "mode_basis", None) is not None for sa in per_element]
    if mode_basis_elements is not None:
        use = [u and bool(g) for u, g in zip(use, mode_basis_elements)]
    out = list(per_element)
    info: dict = {}
    at_node: dict = {}
    align_mode_basis = None
    min_match = 0.9
    for e in range(len(per_element)):
        if use[e]:
            nb = [f for nd in conn[e] for f in at_node.get(int(nd), []) if use[f]]
            same = next((f for f in nb if per_element[f] is per_element[e]), None)
            ref = next((f for f in nb if per_element[f] is not per_element[e]), None)
            if same is not None:                     # the same section: the same (turned) basis
                out[e] = out[same]
                if same in info:
                    info[e] = dict(info[same])
            elif ref is not None:
                if out[ref].mode_basis.n != out[e].mode_basis.n:
                    raise ValueError(
                        f"elements {ref} and {e} (0-based) share a node but their mode bases carry "
                        f"{out[ref].mode_basis.n} and {out[e].mode_basis.n} fields; neighbouring sections need "
                        "the same number of fields")
                if out[e].mode_basis.n > 6:          # six plane-section fields need no turn
                    if align_mode_basis is None:
                        try:
                            align_mode_basis = section_import("mode_basis_alignment", "align_mode_basis")
                        except SectionProviderError as exc:
                            raise ValueError("mode-basis elements on more than one section need the provider's "
                                             "align_mode_basis (section contract 3.20)") from exc
                        min_match = getattr(section_module("mode_basis_alignment"), "MIN_MATCH", min_match)
                    out[e], pair = align_mode_basis(out[ref], out[e])
                    if pair["match"] < min_match:
                        log.warning("the mode basis of element %d does not continue that of element %d "
                                    "(match %.2f)", e, ref, pair["match"])
                    info[e] = {**pair, "reference": ref}
        for nd in conn[e]:
            at_node.setdefault(int(nd), []).append(e)
    return tuple(out), info


def _mode_basis_kinds(mb_rows, assignment, basis_of, modes_of, needs_basis, type_of, solid) -> dict:
    """``{section_id: (basis, modes)}`` of the sections that mode-basis rows use (R23).

    A row of a mode-basis element without a ``[basis]`` column takes the ``beam`` basis. Each
    such section is a 2D one (``section_mesh_2d.txt`` or ``[Section_Mesh_2D]``) and carries one
    basis. A job's mode-basis rows may use several sections (a section per element on a
    tapered member, say); they then ask for one basis and one number of modes, and
    ``align_mode_basis_sections`` turns each section's basis to continue its neighbour's.
    """
    if not mb_rows:
        return {}
    wrong_type = sorted(e for e in mb_rows if type_of and not needs_basis(e))
    if wrong_type:
        raise ValueError(f"element_section.txt gives a [basis] to elements whose type carries no mode basis "
                         f"(LinearGeneralisedModeBeamElement3D and its corotational version do): {wrong_type}")
    not_2d = sorted(e for e in mb_rows if assignment[e] not in solid)
    if not_2d:
        raise ValueError(f"mode-basis elements need 2D sections (section_mesh_2d.txt or [Section_Mesh_2D]); "
                         f"elements {not_2d} have other sections")
    kinds: dict = {}
    for e in sorted(mb_rows):
        kind = (basis_of[e] or "beam", int(modes_of[e]))
        sid = assignment[e]
        if kinds.setdefault(sid, kind) != kind:
            raise ValueError(f"section {sid} is given two mode bases {kinds[sid]} and {kind}; one per section")
    if len(set(kinds.values())) > 1:
        raise ValueError(f"mode-basis elements ask for more than one basis or number of modes "
                         f"({sorted(set(kinds.values()))}); the sections of a job's mode-basis elements carry "
                         "one basis with one number of modes")
    return kinds


def attach_section_analyses(job_dir: str, element_dictionary: dict, hoop: str = "deformable",
                            geometric_stiffness: bool = False) -> dict:
    """Return ``element_dictionary`` with per-element ``SectionAnalysis`` entries when the job has thin-walled sections.

    Looks for ``laminate.txt``, ``section_geometry.txt`` and ``element_section.txt``
    in ``job_dir``. With none present the dictionary is returned unchanged. With
    some but not all present, raises ``FileNotFoundError``. Otherwise adds key
    ``"section_analysis_per_element"``: a tuple aligned with
    ``element_dictionary["ids"]`` holding a ``SectionAnalysis`` for each assigned
    element and ``None`` for the rest. Each section is analysed once. Key
    ``"thin_walled_analysis_per_element"`` holds the ``ThinWalledSectionAnalysis``
    behind each, for stress recovery.

    Rows of ``LinearGBTBeamElement3D`` (or rows with ``[modes]`` / ``[shear_modes]``
    columns) make their sections build GBT matrices with as many modes as any element
    asks for. The dictionary then gains ``"gbt_modes"``, ``"gbt_shear_modes"`` and
    ``"extra_dofs"`` (``n_sv + shear_modes + 2 modes`` for those rows, ``n_sv`` the
    section's Saint-Venant warping modes) for the mesh DOF layout.

    Thin-walled sections use ``hoop`` (default ``"deformable"``: the section deforms in its
    own plane, as the 2D sections do; ``"free"`` keeps it rigid), except sections that a GBT row uses: the cross-section modes carry
    the hoop bending, so those are analysed with ``hoop="restrained"``.

    With ``section_mesh_2d.txt`` the sections it defines are analysed in 2D
    (``SolidSectionAnalysis``, ``SectionAnalysis.from_solid``); they can be assigned in the
    same ``element_section.txt`` as thin-walled ones (section ids must differ). Key
    ``"solid_analysis_per_element"`` then holds the ``SolidSectionAnalysis`` behind each
    (``None`` in ``"thin_walled_analysis_per_element"``). GBT rows on 2D sections use the
    2D section's own modes (``solid.cross_section_modes``) without extra shear-lag modes;
    wall loads need thin-walled sections.

    Sections listed in a ``[Section_Mesh_2D]`` block of ``section_geometry.txt`` are meshed in 2D
    from their walls (``SectionMesh.from_thin_walled``) and analysed like those of
    ``section_mesh_2d.txt``; their meshes also take ply-thickness sensitivities.

    With ``section_matrix.txt`` the sections it defines are given as 6 x 6 stiffness and mass
    tables (``parsing/section_matrix_parser.py``, ``SectionAnalysis.from_matrices``) and are
    assigned in the same ``element_section.txt`` (section ids must differ from the thin-walled
    and 2D ones). They take no GBT modes, taper, wall loads or stress recovery.

    The section provider is imported only when the job has section files, so a job of
    ``section.txt`` sections alone starts without it.

    With ``section_taper.txt`` the listed elements' sections gain the taper (Resal) coupling
    (``SectionAnalysis.with_taper``), GBT rows included. Elements in its ``[Section_Taper_GBT]``
    block get a GBT section that changes shape along the element instead
    (``gbt_taper_sections``), whose modes the beam strains load; key
    ``"gbt_taper_per_element"`` marks them.

    GBT rows on more than one section have their sections' warping and mode bases turned
    to continue each other along the beam (``align_gbt_sections``, pairs by the provider's
    ``gbt_alignment.align_gbt_pair``), since
    neighbouring elements share those amplitudes.

    With ``thermal_load.txt`` the elements it names gain a ``ThermalLoad`` under
    ``"thermal_load_per_element"`` (``pre_processing/thermal_loads.py``).

    With ``section_load.txt`` the mode-basis elements it loads gain an ``ElementSectionLoad``
    under ``"section_load_per_element"`` (``pre_processing/section_loads.py``).

    With ``wall_load.txt`` it also gains ``"wall_load_per_element"``: the generalised
    load per length of each loaded element (``None`` for the rest), in the order of the
    section's GBT mass for GBT rows, else ``[N, F_y, F_z, M_x, M_y, M_z, psi load]``.
    """
    import os

    import numpy as np

    from onedfem.pre_processing.parsing import (
        parse_element_section_bases,
        parse_element_section_cell_modes,
        parse_element_section_modes,
        SECTION_MATRIX_FILE,
        section_matrix_analyses,
    )

    paths = [os.path.join(job_dir, f) for f in (LAMINATE_FILE, SECTION_GEOMETRY_FILE, ELEMENT_SECTION_FILE)]
    present = [os.path.exists(p) for p in paths]
    mesh_path = os.path.join(job_dir, SECTION_MESH_2D_FILE)
    has_mesh = os.path.exists(mesh_path)
    matrix_path = os.path.join(job_dir, SECTION_MATRIX_FILE)
    has_matrix = os.path.exists(matrix_path)
    thermal_path = os.path.join(job_dir, THERMAL_LOAD_FILE)
    has_thermal = os.path.exists(thermal_path)
    sl_path = os.path.join(job_dir, SECTION_LOAD_FILE)
    if not any(present) and not has_mesh and not has_matrix:
        if has_thermal:
            raise ValueError("thermal_load.txt needs elements with a section meshed in 2D (section_mesh_2d.txt, or "
                             "[Section_Mesh_2D] in section_geometry.txt) assigned in element_section.txt")
        if os.path.exists(sl_path):
            raise ValueError(f"{SECTION_LOAD_FILE} needs mode-basis elements on sections meshed in 2D "
                             "(element_section.txt with [basis])")
        return element_dictionary
    # imported only now: a job without section files needs no section provider
    SectionAnalysis = section_import("section_analysis", "SectionAnalysis")
    if has_mesh or has_matrix:
        # 2D sections: element_section.txt is needed; laminate.txt only for its ply materials
        # (or with section_geometry.txt for thin-walled sections alongside)
        need = [paths[2]] + ([paths[0]] if present[1] else [])
    else:
        need = paths
    missing = [os.path.basename(p) for p in need if not os.path.exists(p)]
    if missing:
        raise FileNotFoundError(
            "Thin-walled sections need laminate.txt, section_geometry.txt and element_section.txt; "
            "2D sections need section_mesh_2d.txt and element_section.txt, table sections section_matrix.txt and "
            f"element_section.txt; missing {missing}"
        )
    analyses = section_analyses_from_files(paths[0], paths[1], hoop=hoop) if present[1] else {}
    expansions, thermal = parse_thermal_load_file(thermal_path) if has_thermal else ({}, {})
    solid = solid_analyses_from_files(mesh_path, paths[0] if present[0] else None, expansions) if has_mesh else {}
    meshed = solid_analyses_from_geometry(paths[0], paths[1], expansions) if present[1] else {}
    if has_thermal:
        from onedfem.pre_processing.parsing import parse_ply_material_file

        plies = set(parse_ply_material_file(paths[0])) if present[0] else set()
        check_material_ids(expansions, plies.union(*(a.mesh.materials for a in solid.values())))
    clash = sorted(set(meshed) & set(solid))
    if clash:
        raise ValueError(f"sections {clash} are meshed in 2D by both [Section_Mesh_2D] in section_geometry.txt "
                         "and section_mesh_2d.txt")
    solid.update(meshed)
    matrices = section_matrix_analyses(matrix_path) if has_matrix else {}
    both = sorted(set(analyses) & set(solid))
    if both:
        raise ValueError(f"sections {both} are defined in both section_geometry.txt and section_mesh_2d.txt")
    twice = sorted((set(analyses) | set(solid)) & set(matrices))
    if twice:
        raise ValueError(f"sections {twice} are defined in section_matrix.txt and in section_geometry.txt or "
                         "section_mesh_2d.txt")
    assignment_modes = parse_element_section_modes(paths[2])
    assignment = {e: v[0] for e, v in assignment_modes.items()}
    modes_of = {e: v[1] for e, v in assignment_modes.items()}
    shear_of = {e: v[2] for e, v in assignment_modes.items()}
    basis_of = parse_element_section_bases(paths[2])
    cells_of_element = parse_element_section_cell_modes(paths[2])
    ids = [int(i) for i in np.asarray(element_dictionary["ids"]).ravel()]
    unknown_el = sorted(set(assignment) - set(ids))
    if unknown_el:
        raise ValueError(f"element_section.txt names unknown elements {unknown_el}")
    unknown_sec = sorted(set(assignment.values()) - set(analyses) - set(solid) - set(matrices))
    if unknown_sec:
        raise ValueError(f"element_section.txt names unknown sections {unknown_sec}")
    types = element_dictionary.get("types")
    type_of = {} if types is None else {e: str(t) for e, t in zip(ids, np.asarray(types).ravel())}
    from onedfem.pre_processing.element_library import ElementFactory

    def has_modes(e):
        t = type_of.get(e, "")
        return bool(t) and bool(ElementFactory.capability(t, "cross_section_modes", False))

    def needs_basis(e):
        t = type_of.get(e, "")
        return bool(t) and bool(ElementFactory.capability(t, "needs_mode_basis", False))

    mb_rows = {e for e in assignment if needs_basis(e) or basis_of[e]}
    mb_kind = _mode_basis_kinds(mb_rows, assignment, basis_of, modes_of, needs_basis, type_of, solid)
    # sections of corotational mode-basis elements: their local energy needs the Brazier terms
    mb_large = {assignment[e] for e in mb_rows
                if ElementFactory.capability(type_of.get(e, ""), "needs_mode_basis_brazier", False)}
    gbt_rows = {e for e in assignment if e not in mb_rows and (has_modes(e) or modes_of[e] or shear_of[e])}
    gbt_matrix = sorted(e for e in gbt_rows if assignment[e] in matrices)
    if gbt_matrix:
        raise ValueError(f"table sections (section_matrix.txt) have no cross-section modes; elements {gbt_matrix} "
                         "ask for GBT")
    gbt_solid_shear = sorted(e for e in gbt_rows if assignment[e] in solid and shear_of[e])
    if gbt_solid_shear:
        raise ValueError(f"2D sections offer no extra shear-lag modes; elements {gbt_solid_shear} ask for [shear_modes]")
    not_gbt = sorted(e for e in gbt_rows if type_of and not has_modes(e))
    if not_gbt:
        raise ValueError(
            f"element_section.txt gives [modes] / [shear_modes] to elements whose type has no cross-section "
            f"modes ({', '.join(ElementFactory.types_with('cross_section_modes'))}): {not_gbt}"
        )
    for sid in {assignment[e] for e in gbt_rows} - set(solid):
        analyses[sid] = _restrained(analyses[sid])
    cells = {sid: False for sid in (*analyses, *solid)}
    for e in gbt_rows:
        cells[assignment[e]] = cells[assignment[e]] or cells_of_element[e]
    mixed = sorted(e for e in gbt_rows if cells[assignment[e]] != cells_of_element[e])
    if mixed:
        raise ValueError(f"elements {mixed} share a section with elements that ask for [cell_modes] but do not "
                         "ask for them: a section is built with them or without")
    cells_solid = sorted(e for e in gbt_rows if assignment[e] in solid and cells_of_element[e])
    if cells_solid:
        raise ValueError(f"[cell_modes] needs thin-walled sections; elements {cells_solid} have 2D sections")
    max_modes = {sid: 0 for sid in (*analyses, *solid)}
    max_shear = {sid: 0 for sid in (*analyses, *solid)}
    # an element that changes shape builds its own GBT matrices ([Section_Taper_GBT]): not twice
    taper_path = os.path.join(job_dir, SECTION_TAPER_FILE)
    gbt_tapers = _gbt_taper_rows(taper_path) if os.path.exists(taper_path) else {}
    gbt_sections = {assignment[e] for e in gbt_rows if e not in gbt_tapers}
    for e in gbt_rows:
        sid = assignment[e]
        max_modes[sid] = max(max_modes[sid], modes_of[e])
        max_shear[sid] = max(max_shear[sid], shear_of[e])
    for sid in gbt_sections & set(analyses):
        warn_off_line_gbt(analyses[sid], sid, max_modes[sid])
    per_section = {
        sid: SectionAnalysis.from_thin_walled(
            a, sid, **({"gbt": True, "gbt_modes": max_modes[sid], "gbt_shear_modes": max_shear[sid],
                        **_cell_modes_kw(cells[sid])}
                       if sid in gbt_sections else {})
        )
        for sid, a in analyses.items()
    }
    per_section.update({
        sid: SectionAnalysis.from_solid(
            a, sid, gbt_modes=max_modes[sid], gbt=sid in gbt_sections,
            **({"mode_basis": mb_kind[sid][0], "mode_basis_modes": mb_kind[sid][1],
                **({"mode_basis_geometric_tensor": True} if geometric_stiffness else {}),
               **({"mode_basis_brazier": True} if sid in mb_large else {})}
               if sid in mb_kind else {}),
        )
        for sid, a in solid.items()
    })
    per_section.update(matrices)
    per_element = tuple(per_section[assignment[e]] if e in assignment else None for e in ids)
    tapers = {}
    if os.path.exists(taper_path):
        from onedfem.pre_processing.parsing import parse_section_taper_2d, parse_section_taper_file

        tapers = parse_section_taper_file(taper_path)
        rows_2d = parse_section_taper_2d(taper_path)
        unassigned = sorted(e for e in (*tapers, *rows_2d, *gbt_tapers) if e not in assignment)
        if unassigned:
            raise ValueError(f"section_taper.txt names elements without a section in element_section.txt: {unassigned}")
        no_modes = sorted(e for e in gbt_tapers if e not in gbt_rows or not modes_of[e] or assignment[e] in solid)
        if no_modes:
            raise ValueError(f"[Section_Taper_GBT] needs thin-walled sections with cross-section modes ([modes] in "
                             f"element_section.txt); elements {no_modes} have none")
        twice = sorted(set(gbt_tapers) & (set(tapers) | set(rows_2d)))
        if twice:
            raise ValueError(f"section_taper.txt gives elements {twice} a row in [Section_Taper_GBT] and in another "
                             "block: the GBT row already holds the taper's coupling")
        tabled = sorted(e for e in (*tapers, *rows_2d) if assignment[e] in matrices)
        if tabled:
            raise ValueError(f"section_taper.txt names elements with table sections (section_matrix.txt), whose "
                             f"tables already hold their stiffness: {tabled}")
        tapers.update(solid_tapers(rows_2d, tapers, solid))
        gbt_sections_at = (gbt_taper_sections(gbt_tapers, assignment, max_modes, max_shear, analyses, cells)
                           if gbt_tapers else {})
        per_element = tuple(sa.with_taper(tapers[e]) if e in tapers else gbt_sections_at.get(e, sa)
                            for e, sa in zip(ids, per_element))
    null_warping = None
    unpadded = per_element
    if gbt_rows:
        per_element, null_warping = pad_gbt_sections(per_element, [e in gbt_rows for e in ids])
    align = {}
    if gbt_rows and "connectivity" in element_dictionary and len(
            {id(sa) for e, sa in zip(ids, per_element) if e in gbt_rows}) > 1:
        per_element, align = align_gbt_sections(per_element, element_dictionary["connectivity"],
                                                [e in gbt_rows for e in ids])
    mb_align: dict = {}
    if len(mb_kind) > 1:
        if "connectivity" not in element_dictionary:
            raise ValueError("mode-basis elements on more than one section need the element connectivity")
        per_element, mb_align = align_mode_basis_sections(per_element, element_dictionary["connectivity"],
                                                          [e in mb_rows for e in ids])
    out = {
        **element_dictionary,
        SECTION_ANALYSIS_KEY: per_element,
        THIN_WALLED_KEY: tuple(analyses.get(assignment[e]) if e in assignment else None for e in ids),
    }
    if solid:
        out[SOLID_KEY] = tuple(solid.get(assignment[e]) if e in assignment else None for e in ids)
    if tapers:
        out[TAPER_KEY] = tuple(tapers.get(e) for e in ids)
    if gbt_tapers:
        out[GBT_TAPER_KEY] = tuple(e in gbt_tapers for e in ids)
    if null_warping is not None:
        out[GBT_NULL_WARPING_KEY] = null_warping_vectors(unpadded, null_warping, align)
    if gbt_rows:
        out["gbt_modes"] = np.array([modes_of.get(e, 0) if e in gbt_rows else 0 for e in ids], dtype=int)
        out["gbt_shear_modes"] = np.array([shear_of.get(e, 0) if e in gbt_rows else 0 for e in ids], dtype=int)
    if mb_align:
        out[MODE_BASIS_ALIGNMENT_KEY] = mb_align
    if gbt_rows or mb_rows:
        section_of = dict(zip(ids, per_element))

        def extra(e):
            if e in gbt_rows:
                return section_of[e].gbt_sv_modes + shear_of[e] + 2 * modes_of[e]
            if e in mb_rows:
                return per_section[assignment[e]].mode_basis.n - 6
            return 0

        out["extra_dofs"] = np.array([extra(e) for e in ids], dtype=int)

    if has_thermal:
        tapered = {*tapers, *gbt_tapers}
        out[THERMAL_KEY] = thermal_loads_per_element(ids, thermal, assignment, solid, type_of, tapered)

    if os.path.exists(sl_path):
        out[SECTION_LOAD_KEY] = section_loads_per_element(
            ids, parse_section_load_file(sl_path), element_dictionary["connectivity"], assignment, solid, type_of)

    wl_path = os.path.join(job_dir, WALL_LOAD_FILE)
    if os.path.exists(wl_path):
        from onedfem.pre_processing.parsing import parse_wall_load_file
        CrossSectionModes = section_import("thin_walled", "CrossSectionModes")

        loads = parse_wall_load_file(wl_path)
        not_thin = sorted(e for e in loads if e not in assignment or assignment[e] not in analyses)
        if not_thin:
            raise ValueError(f"wall_load.txt loads elements without a thin-walled section: {not_thin}")
        modes_cache = {}
        per_load: list = []
        for e in ids:
            if e not in loads:
                per_load.append(None)
                continue
            sid = assignment[e]
            if e in gbt_rows:
                if sid not in modes_cache:
                    modes_cache[sid] = CrossSectionModes(analyses[sid], **({"cell_modes": True} if cells[sid] else {}))
                f = modes_cache[sid].wall_load(loads[e], max_modes[sid], max_shear[sid])
                k = ids.index(e)
                if null_warping is not None and null_warping[k]:   # no load on a padded warping field
                    own = unpadded[k].gbt_sv_modes
                    f = np.insert(f, [6 + own] * null_warping[k], 0.0)
                if k in align:                       # the element's bases were turned (gbt_alignment)
                    mass_transform = section_import("gbt_alignment", "mass_transform")

                    f = mass_transform(per_element[k], align[k]["Rw"], align[k]["Rm"]).T @ f
                per_load.append(f)
            else:
                per_load.append(analyses[sid].wall_load_resultant(loads[e]))
        out["wall_load_per_element"] = tuple(per_load)
    if mb_rows:
        from onedfem.pre_processing.mode_basis_supports import attach_mode_basis_supports

        out = attach_mode_basis_supports(job_dir, out, per_element)
    elif os.path.exists(os.path.join(job_dir, "mode_basis_support.txt")):
        raise ValueError("mode_basis_support.txt needs mode-basis elements (LinearGeneralisedModeBeamElement3D)")
    return out
