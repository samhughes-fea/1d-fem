# Current-chord frame for Updated-Lagrangian beams (local x along the live chord).

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, List, Optional, Tuple

import numpy as np

from onedfem.pre_processing.element_library.element_frame import node_dof_rotation, straight_frame
from onedfem.pre_processing.element_library.nonlinear.own_states import padded, states_from_strains


@dataclass
class CurrentChordFrameOperator:
    """Map increment DOFs between global axes and the current chord."""

    def rotation(self, node_coords: np.ndarray) -> np.ndarray:
        c = np.asarray(node_coords, dtype=np.float64)
        return straight_frame(c[0], c[1])

    def dof_map(self, node_coords: np.ndarray, n_dof: int) -> np.ndarray:
        R = self.rotation(node_coords)
        return node_dof_rotation(R, R, int(n_dof))

    def pad_sigma(self, K_mat: np.ndarray, K_sigma: np.ndarray) -> np.ndarray:
        n = K_mat.shape[0]
        if K_sigma.shape[0] == n:
            return K_sigma
        Ks = np.zeros_like(K_mat)
        m = min(n, K_sigma.shape[0])
        Ks[:m, :m] = K_sigma[:m, :m]
        return Ks


class UpdatedLagrangianChordMixin:
    """Local ``K_mat``/``K_σ`` on the current chord, rotated to global increment DOFs."""

    if TYPE_CHECKING:  # provided by the element class the mixin is combined with
        current_chord_frame_operator: CurrentChordFrameOperator
        node_coords: np.ndarray
        _U_ref: np.ndarray
        _ul_T: np.ndarray

        def _increment(self, U_e: np.ndarray) -> np.ndarray: ...
        def _get_K_0_current(self) -> np.ndarray: ...
        def linear_geometric_stiffness_matrix(self, U_e: Any) -> Any: ...
        def element_stiffness_matrix(self) -> Any: ...

    def _rebuild_ul_T(self) -> None:
        n = int(getattr(self, "_U_ref", np.zeros(12)).size)
        self._ul_T = self.current_chord_frame_operator.dof_map(self.node_coords, n)

    def _ul_local_increment(self, U_e: np.ndarray):
        u = self._increment(U_e)
        T = getattr(self, "_ul_T", None)
        if T is None or T.shape[0] != u.size:
            self._rebuild_ul_T()
            T = self._ul_T
        return T @ u, T

    def _reference_state(self):
        """``(f, u)`` of the reference, in its chord's axes: the nodal forces it carries and the
        displacements that strained it, summed over the steps so far (zero before the first update)."""
        state = getattr(self, "_ul_reference", None)
        if state is None:
            zero = np.zeros(self._U_ref.size, dtype=np.float64)
            return zero, zero
        return state

    def _local_stiffness(self, u_loc: np.ndarray):
        """Material stiffness, and the geometric stiffness of the reference's forces and the increment's."""
        K_mat = self._get_K_0_current()
        K_sigma = np.asarray(self.linear_geometric_stiffness_matrix(self._reference_state()[1] + u_loc),
                             dtype=np.float64)
        return K_mat, self.current_chord_frame_operator.pad_sigma(K_mat, K_sigma)

    def _carry_state(self, U_e: np.ndarray) -> None:
        """Keep the forces and strains of the state ``U_e`` before the reference moves there (EL-008).

        They turn with the chord, so their components in its axes stay. The geometric term of the
        step is left out: it is the same turn to first order.
        """
        u_loc, _ = self._ul_local_increment(U_e)
        f, u = self._reference_state()
        self._ul_reference = (f + self._get_K_0_current() @ u_loc, u + u_loc)
        # the strains at the Gauss points likewise, each step's on its own chord, as the forces have them (PP-007)
        steps = self._step_strains(u_loc)
        kept = getattr(self, "_ul_strains", None)
        self._ul_strains = steps if kept is None else [a + b for a, b in zip(kept, steps)]

    def _step_strains(self, u_loc: np.ndarray) -> List[np.ndarray]:
        """``B u_loc`` at the Gauss points of the chord the increment ``u_loc`` is measured on."""
        return [gp.B_matrix @ padded(u_loc, gp.B_matrix.shape[1]) for gp in self.element_stiffness_matrix().gauss_data]

    def tangent_stiffness_matrix(self, U_e: np.ndarray) -> np.ndarray:
        u_loc, T = self._ul_local_increment(U_e)
        K_mat, K_sigma = self._local_stiffness(u_loc)
        return T.T @ (K_mat + K_sigma) @ T

    def internal_force_vector(self, U_e: np.ndarray) -> np.ndarray:
        """Forces of the reference state plus those of the increment since."""
        u_loc, T = self._ul_local_increment(U_e)
        K_mat, K_sigma = self._local_stiffness(u_loc)
        return T.T @ (self._reference_state()[0] + K_mat @ u_loc + K_sigma @ u_loc)

    def gauss_point_states(self, U_e: np.ndarray,
                           gauss_data: List[Any]) -> Optional[List[Tuple[np.ndarray, np.ndarray, float]]]:
        """``(strain, section forces, energy per length)`` at the Gauss points, in the current chord's axes
        (PP-007): the strains of all the steps, each ``B`` of its step's chord on its increment, as the
        element's carried forces have them (``_carry_state``).

        ``None`` for a state other than the last reference (a snapshot of a transient job before its last
        step): the element keeps only its last state, and the turn since cannot be taken out.
        """
        u_loc, _ = self._ul_local_increment(U_e)
        if np.linalg.norm(u_loc) > 1e-9 * max(1.0, float(np.linalg.norm(self._reference_state()[1]))):
            return None
        kept = getattr(self, "_ul_strains", None)
        strains = self._step_strains(u_loc) if kept is None else kept
        if len(strains) != len(gauss_data):
            return None
        return states_from_strains(self, gauss_data, strains)
