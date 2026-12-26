# processing/eigen/hydrostatic.py
"""Assemble the weight and buoyancy prestress (``element_library.hydrostatic``) for eigen jobs.

``hydrostatic_prestress`` solves the static state ``(K + K_load) U_s = f_s`` on the
free DOFs and returns the stiffness the eigenproblem gains,
``K_h = K_load + K_sigma(U_s)``. The mass matrix is unchanged. Rotating-frame jobs
take ``f_s`` and ``K_load`` into their centrifugal state instead
(``rotating_frame_vibration(static_load=...)``), so the two prestresses add in one
static solve.

Public API
----------
HydrostaticState, assemble_hydrostatic, hydrostatic_prestress, write_hydrostatic.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from onedfem.pre_processing.element_library.hydrostatic import (
    Hydrostatic,
    HydrostaticObject,
    element_hydrostatic,
    hydrostatic_per_element,
)

__all__ = ["HydrostaticState", "assemble_hydrostatic", "hydrostatic_prestress", "write_hydrostatic"]


@dataclass
class HydrostaticState:
    """The static weight-and-buoyancy state and the stiffness it adds (global DOFs)."""

    f_s: npt.NDArray[np.float64]
    K_load: sp.csr_matrix
    U_s: npt.NDArray[np.float64]
    K_h: sp.csr_matrix
    element_objects: List[HydrostaticObject] = field(default_factory=list)


def _dof_maps(elements) -> List[np.ndarray]:
    return [np.asarray(e.assemble_global_dof_indices(), dtype=np.int64).ravel() for e in elements]


def assemble_hydrostatic(elements: Sequence, coordinates: npt.ArrayLike, connectivity: Sequence,
                         models: Sequence[Hydrostatic], total_dof: int):
    """Global ``f_s`` (n,), ``K_load`` (sparse) and the element objects; one model per element."""
    xyz = np.asarray(coordinates, dtype=np.float64)
    elements = list(elements)
    models = list(models)
    if len(models) != len(elements):
        raise ValueError(f"need one Hydrostatic per element: {len(models)} for {len(elements)} elements")
    f = np.zeros(total_dof)
    rows, cols, data, objs = [], [], [], []
    for elem, dofs, (n0, n1), m in zip(elements, _dof_maps(elements), connectivity, models):
        o = element_hydrostatic(elem, xyz[int(n0)], xyz[int(n1)], m, n_dof=dofs.size)
        objs.append(o)
        f[dofs] += o.f_s
        r, c = np.meshgrid(dofs, dofs, indexing="ij")
        rows.append(r.ravel())
        cols.append(c.ravel())
        data.append(o.K_load.ravel())
    if not data:
        return f, sp.csr_matrix((total_dof, total_dof)), objs
    K_load = sp.coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                           shape=(total_dof, total_dof)).tocsr()
    return f, K_load, objs


def _free(total_dof: int, bc_dofs) -> np.ndarray:
    fixed = np.zeros(total_dof, dtype=bool)
    if bc_dofs is not None and np.size(bc_dofs):
        fixed[np.asarray(bc_dofs, dtype=np.int64)] = True
    return np.flatnonzero(~fixed)


def hydrostatic_prestress(elements: Sequence, coordinates, connectivity, K: sp.spmatrix, bc_dofs,
                          simulation_settings: Dict[str, Any]) -> Optional[HydrostaticState]:
    """The weight-and-buoyancy state of a still structure, or None when the model is off."""
    from onedfem.processing.buckling.linear_buckling import assemble_global_geometric_stiffness

    elements = list(elements)
    models = hydrostatic_per_element(simulation_settings, len(elements))
    if models is None:
        return None
    n = K.shape[0]
    f, K_load, objs = assemble_hydrostatic(elements, coordinates, connectivity, models, n)
    free = _free(n, bc_dofs)
    ix = np.ix_(free, free)
    U = np.zeros(n)
    K_t = sp.csr_matrix(K) + K_load
    K_h = K_load
    if np.any(f[free]):
        U[free] = spla.spsolve(sp.csc_matrix(K_t[ix]), f[free])
        K_h = K_load + assemble_global_geometric_stiffness(elements, U, n)
    return HydrostaticState(f_s=f, K_load=K_load, U_s=U, K_h=sp.csr_matrix(K_h), element_objects=objs)


def write_hydrostatic(objs: Sequence[HydrostaticObject], f_s, U_s, out_dir: str) -> str:
    """Write the model, ``f_static.csv``, ``U_static.csv`` and ``hydrostatic_gauss.csv`` under ``out_dir``."""
    os.makedirs(out_dir, exist_ok=True)
    if objs:
        m = objs[0].model
        with open(os.path.join(out_dir, "hydrostatic_model.txt"), "w", encoding="utf-8") as handle:
            handle.write(f"gravity = {m.gravity[0]}, {m.gravity[1]}, {m.gravity[2]}\n")
            handle.write(f"weight = {str(m.weight).lower()}\n")
            if m.rho_fluid > 0.0:
                handle.write(f"rho_fluid = {m.rho_fluid}\n")
                handle.write("buoyancy = rho_fluid * area * |g| against gravity, at centre (X, Y in B)\n")
            else:
                handle.write("buoyancy = buoyancy_per_length against gravity, at centre (X, Y in B)\n")
            handle.write("note = dead loads at the undeformed section; prestress only, mass unchanged\n")
    np.savetxt(os.path.join(out_dir, "f_static.csv"), np.asarray(f_s), delimiter=",")
    np.savetxt(os.path.join(out_dir, "U_static.csv"), np.asarray(U_s), delimiter=",")
    path = os.path.join(out_dir, "hydrostatic_gauss.csv")
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("element_id,xi,weight,jacobian,point,area,buoyancy_per_length,r_x,r_y,r_z,f_x,f_y,f_z\n")
        for o in objs:
            for g in o.gauss_data:
                for k in range(g.offsets.shape[0]):
                    handle.write(",".join(str(v) for v in (
                        o.element_id, g.xi, g.weight, g.jacobian, k,
                        o.model.area if o.model.rho_fluid > 0.0 else "", o.model.buoyancy_per_length,
                        *g.offsets[k], *g.forces[k])) + "\n")
    return path
