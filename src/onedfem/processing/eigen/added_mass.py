# processing/eigen/added_mass.py
"""Assemble the labelled added-mass matrix onto global DOFs.

Two labelled models: ``strip_heave``, element by element, and ``matrix``, a full
matrix over stations along the span (``added_mass_matrix``), which couples the
bending freedoms of the whole beam. The structural mass is unchanged unless the
settings turn one on. ``M_total = M + M_a``. This is not a measured frequency in water.

Public API
----------
assemble_added_mass, assemble_added_mass_matrix, add_labelled_added_mass,
write_added_mass_gauss, write_added_mass_stations.
"""

from __future__ import annotations

import os
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

from onedfem.pre_processing import (
    AddedMass,
    AddedMassMatrix,
    AddedMassObject,
    AddedMassStation,
    added_mass_matrix_from_settings,
    added_mass_per_element,
    added_mass_stations,
    edgewise_added_mass,
    element_added_mass,
)

__all__ = [
    "assemble_added_mass",
    "assemble_added_mass_matrix",
    "add_labelled_added_mass",
    "write_added_mass_gauss",
    "write_added_mass_stations",
    "mesh_arrays",
]


def mesh_arrays(settings: Dict[str, Any]):
    """Node coordinates and element connectivity from a runner ``settings`` dict."""
    grid = settings.get("grid_dictionary") or {}
    mesh = settings.get("mesh_dictionary") or {}
    coords = grid.get("coordinates")
    if coords is None:
        coords = mesh.get("coordinates")
    conn = (settings.get("element_dictionary") or {}).get("connectivity")
    return coords, conn


def _dof_maps(elements) -> List[np.ndarray]:
    return [np.asarray(e.assemble_global_dof_indices(), dtype=np.int64).ravel() for e in elements]


def assemble_added_mass(
    elements: Sequence,
    coordinates: npt.ArrayLike,
    connectivity: Sequence,
    model: Union[AddedMass, Sequence[AddedMass]],
    total_dof: int,
) -> Tuple[sp.csr_matrix, List[AddedMassObject]]:
    """Global ``M_a`` (sparse) and the per-element added-mass objects.

    ``model`` is one ``AddedMass`` for every element or one per element.
    """
    xyz = np.asarray(coordinates, dtype=np.float64)
    elements = list(elements)
    models = [model] * len(elements) if isinstance(model, AddedMass) else list(model)
    if len(models) != len(elements):
        raise ValueError(f"need one AddedMass per element: {len(models)} for {len(elements)} elements")
    rows, cols, data = [], [], []
    objs: List[AddedMassObject] = []
    for elem, dofs, (n0, n1), m in zip(elements, _dof_maps(elements), connectivity, models):
        o = element_added_mass(elem, xyz[int(n0)], xyz[int(n1)], m, n_dof=dofs.size)
        objs.append(o)
        r, c = np.meshgrid(dofs, dofs, indexing="ij")
        rows.append(r.ravel())
        cols.append(c.ravel())
        data.append(o.M_a.ravel())
    if not data:
        return sp.csr_matrix((total_dof, total_dof)), objs
    M_a = sp.coo_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=(total_dof, total_dof),
    ).tocsr()
    return M_a, objs


def write_added_mass_gauss(objs: Sequence[AddedMassObject], out_dir: str) -> str:
    """Write the labelled model and ``added_mass_gauss.csv`` under ``out_dir``."""
    os.makedirs(out_dir, exist_ok=True)
    if objs:
        model = objs[0].model
        with open(os.path.join(out_dir, "added_mass_model.txt"), "w", encoding="utf-8") as handle:
            handle.write(f"model = {model.model}\n")
            handle.write(f"formula = {model.formula}\n")
            handle.write(f"source = {model.source}\n")
            if model.chord is not None:
                handle.write(f"rho_fluid = {model.rho_fluid}\n")
            if all(o.model == model for o in objs):
                handle.write(f"mass_per_length = {model.mass_per_length}\n")
                handle.write(f"inertia_per_length = {model.inertia_per_length}\n")
                if model.chord is not None:
                    handle.write(f"chord = {model.chord}\n")
                handle.write(f"midchord = {model.midchord[0]}, {model.midchord[1]}\n")
            else:
                handle.write("mass_per_length = per element (added_mass_gauss.csv)\n")
                if model.chord is not None:
                    handle.write("chord = per element (added_mass_gauss.csv)\n")
                handle.write("midchord = per element (added_mass_gauss.csv)\n")
            if model.chord_direction is None:
                handle.write(f"heave_local_axis = {model.heave_local_axis}\n")
            else:
                handle.write("heave = plate normal from chord_direction (B section components)\n")
            if model.chord is not None:
                handle.write(f"rotary_inertia = {str(model.rotary_inertia).lower()}\n")
            handle.write(
                "note = labelled potential-flow model; not a measured frequency in water\n"
            )
    path = os.path.join(out_dir, "added_mass_gauss.csv")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(
            "element_id,xi,weight,jacobian,mass_per_length,e_x,e_y,e_z,"
            "chord,midchord_X,midchord_Y,r_x,r_y,r_z,inertia_per_length\n"
        )
        for obj in objs:
            for g in obj.gauss_data:
                handle.write(
                    ",".join(
                        str(v)
                        for v in (
                            obj.element_id,
                            g.xi,
                            g.weight,
                            g.jacobian,
                            g.mass_per_length,
                            *g.direction,
                            "" if obj.model.chord is None else obj.model.chord,
                            *obj.model.midchord,
                            *g.offset,
                            g.inertia_per_length,
                        )
                    )
                    + "\n"
                )
    return path


def assemble_added_mass_matrix(
    elements: Sequence,
    coordinates: npt.ArrayLike,
    connectivity: Sequence,
    matrix: AddedMassMatrix,
    total_dof: int,
) -> Tuple[sp.csr_matrix, List[AddedMassStation]]:
    """Global ``M_a = G_h^T heave_kg G_h + G_p^T pitch_kg_m2 G_p`` (+ edgewise, if given; sparse) and the stations.

    ``G_h`` and ``G_p`` hold each station's heave and pitch rows
    (``added_mass_stations``). ``M_a`` is dense over the DOFs of the elements that
    hold a station, and symmetric.
    """
    stations = added_mass_stations(elements, coordinates, connectivity, matrix)
    dofs = np.unique(np.concatenate([st.dofs for st in stations]))
    where = {int(d): k for k, d in enumerate(dofs)}
    n = matrix.n_stations
    G_h = np.zeros((n, dofs.size))
    G_p = np.zeros((n, dofs.size))
    for st in stations:
        cols = [where[int(d)] for d in st.dofs]
        np.add.at(G_h[st.index], cols, st.Phi_heave)
        np.add.at(G_p[st.index], cols, st.Phi_pitch)
    block = G_h.T @ matrix.heave_kg @ G_h
    if matrix.has_pitch:
        block += G_p.T @ matrix.pitch_kg_m2 @ G_p
    block = 0.5 * (block + block.T)
    r, c = np.meshgrid(dofs, dofs, indexing="ij")
    coo_rows: List[np.ndarray] = [r.ravel()]
    coo_cols: List[np.ndarray] = [c.ravel()]
    coo_data: List[np.ndarray] = [block.ravel()]
    for e_dofs, M_e in edgewise_added_mass(elements, coordinates, connectivity, matrix):
        r, c = np.meshgrid(e_dofs, e_dofs, indexing="ij")
        coo_rows.append(r.ravel())
        coo_cols.append(c.ravel())
        coo_data.append(M_e.ravel())
    M_a = sp.coo_matrix((np.concatenate(coo_data), (np.concatenate(coo_rows), np.concatenate(coo_cols))),
                        shape=(total_dof, total_dof)).tocsr()
    return M_a, stations


def write_added_mass_stations(matrix: AddedMassMatrix, stations: Sequence[AddedMassStation], out_dir: str) -> str:
    """Write the labelled model and ``added_mass_stations.csv`` under ``out_dir``."""
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "added_mass_model.txt"), "w", encoding="utf-8") as handle:
        handle.write(f"model = {matrix.model}\n")
        handle.write(f"formula = {matrix.formula}\n")
        handle.write(f"source = {matrix.source}\n")
        if matrix.matrix_source:
            handle.write(f"matrix_source = {matrix.matrix_source}\n")
        handle.write(f"stations = {matrix.n_stations}\n")
        handle.write(f"span_m = {matrix.span_m[0]!r} to {matrix.span_m[-1]!r}\n")
        handle.write(f"heave_kg_sum = {float(matrix.heave_kg.sum())!r}\n")
        handle.write(f"pitch = {'given' if matrix.has_pitch else 'none'}\n")
        if matrix.has_pitch:
            handle.write(f"pitch_note = {matrix.pitch_note}\n")
        if matrix.has_edgewise:
            m_e = matrix.edgewise_mass_per_length
            value = f"{float(m_e)!r}" if m_e.ndim == 0 else f"{m_e.size} stations, linear between them"
            handle.write(f"edgewise_mass_per_length = {value}\n")
        else:
            handle.write("edgewise = none\n")
        if matrix.chord_direction is None:
            handle.write(f"heave_local_axis = {matrix.heave_local_axis}\n")
        else:
            handle.write("heave = plate normal from chord_direction (B section components)\n")
        handle.write("note = labelled potential-flow model; not a measured frequency in water\n")
    path = os.path.join(out_dir, "added_mass_stations.csv")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("station,span_m,element_id,xi,e_x,e_y,e_z,r_x,r_y,r_z,heave_kg_diagonal\n")
        for st in stations:
            handle.write(",".join(str(v) for v in (
                st.index, st.span_m, st.element_id, st.xi, *st.direction, *st.offset, st.heave_kg_diagonal)) + "\n")
    return path


def add_labelled_added_mass(
    M: sp.spmatrix,
    *,
    elements: Sequence,
    coordinates: npt.ArrayLike,
    connectivity: Sequence,
    simulation_settings: Dict[str, Any],
    total_dof: int,
    results_dir: Optional[str] = None,
) -> Tuple[sp.csr_matrix, Optional[List[AddedMassObject]]]:
    """Add the labelled ``M_a`` when a model is on; otherwise return ``M``.

    ``strip_heave``: ``chord``, ``midchord`` and ``chord_direction`` may be given
    per element (``added_mass_per_element``); with ``results_dir`` set, writes
    ``added_mass/added_mass_gauss.csv``. ``matrix`` (``added_mass_matrix_from_settings``):
    the full matrix over the span; the second value is then the list of
    ``AddedMassStation`` and ``added_mass/added_mass_stations.csv`` is written.
    """
    elements = list(elements)
    M_csr = sp.csr_matrix(M)
    matrix = added_mass_matrix_from_settings(simulation_settings)
    if matrix is not None:
        M_a, stations = assemble_added_mass_matrix(elements, coordinates, connectivity, matrix, total_dof)
        if results_dir:
            write_added_mass_stations(matrix, stations, os.path.join(results_dir, "added_mass"))
        return (M_csr + M_a).tocsr(), stations  # type: ignore[return-value]
    model = added_mass_per_element(simulation_settings, len(elements))
    if model is None:
        return M_csr, None
    M_a, objs = assemble_added_mass(elements, coordinates, connectivity, model, total_dof)
    if results_dir:
        write_added_mass_gauss(objs, os.path.join(results_dir, "added_mass"))
    return (M_csr + M_a).tocsr(), objs
