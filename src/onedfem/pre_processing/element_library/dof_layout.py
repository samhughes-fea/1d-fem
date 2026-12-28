"""
Mesh-wide nodal DOF layout.

Every node carries the six standard beam DOFs ``UX, UY, UZ, RX, RY, RZ`` followed by
the same number of *extra* DOFs: warping amplitudes and, later, cross-section mode
amplitudes. The number of extra DOFs is the largest any element row asks for:

* ``[warping] = 1`` (Vlasov ``chi`` or Benscoter ``psi``) asks for one;
* an optional ``element_dictionary["extra_dofs"]`` integer per row asks for that many
  (cross-section mode elements set it);
* the linear Reddy and Levinson elements ask for two (the slopes ``v'``, ``w'``).

Global numbering is node-major with a fixed stride
``mesh_dof_per_node = 6 + mesh_extra_dofs``:
``global_dof = node_id * mesh_dof_per_node + local_index``.

Element vectors keep their own order: the six standard DOFs of node 1, those of node 2,
then the element's extra DOFs of node 1, then those of node 2 (see
``Element1DBase.assemble_global_dof_indices``). An element with fewer extra DOFs than the
mesh uses the first ones of each node; the rest are not touched by it.

DOF names in ``prescribed_displacement.txt``: the six standard names, ``Q1 … Qn`` for the
extra DOFs, ``W`` / ``CHI`` as aliases of ``Q1``, and ``Q*`` for all the extra DOFs of a node
(``parsing.dof_names``).
"""

from __future__ import annotations

from typing import Any, Dict

import numpy as np

from onedfem.pre_processing.element_library.beam_warping import element_warping_stiffness_on, mesh_uses_warping_dof
from onedfem.pre_processing.parsing import STANDARD_DOFS_PER_NODE



def type_extra_dofs(type_name: str) -> int:
    """Extra nodal DOFs element type ``type_name`` always carries (its ``extra_dofs`` class attribute)."""
    from onedfem.pre_processing.element_library.element_factory import ElementFactory

    return int(ElementFactory.capability(type_name, "extra_dofs", 0) or 0)


def row_extra_dofs(element_dictionary: Dict[str, Any], idx: int) -> int:
    """Extra nodal DOFs element row ``idx`` asks for (0 for a plain six-DOF element)."""
    n = 0
    extra = element_dictionary.get("extra_dofs")
    if extra is not None:
        n = max(n, int(np.asarray(extra).ravel()[idx]))
    types = element_dictionary.get("types")
    type_str = "" if types is None else str(np.asarray(types).ravel()[idx])
    if element_warping_stiffness_on(element_dictionary, idx, type_str):
        n = max(n, 1)
    return max(n, type_extra_dofs(type_str))


def mesh_extra_dofs(element_dictionary: Dict[str, Any]) -> int:
    """Extra DOFs every node carries: the largest any row asks for."""
    n = 0
    extra = element_dictionary.get("extra_dofs")
    if extra is not None and np.asarray(extra).size:
        n = int(np.max(np.asarray(extra)))
    if mesh_uses_warping_dof(element_dictionary):
        n = max(n, 1)
    types = element_dictionary.get("types")
    if types is not None:
        for t in np.asarray(types).ravel():
            n = max(n, type_extra_dofs(str(t)))
    return n


def mesh_dof_per_node(element_dictionary: Dict[str, Any] | None) -> int:
    """Nodal stride of the global numbering (6 for a plain mesh, 7 with warping, …)."""
    if element_dictionary is None:
        return STANDARD_DOFS_PER_NODE
    return STANDARD_DOFS_PER_NODE + mesh_extra_dofs(element_dictionary)
