# pre_processing/element_library/linear/beam/fosdt/section_field/linear_section_field_3D.py
"""
2-node 3D beam whose two nodes each carry their own section fields ([R26](docs/r/R26_section_field_beam.md)).

**Kinematics:** the section's nodal displacement is ``U_i = Phi_i c_i`` at node ``i`` and ``U`` itself is
interpolated linearly between the nodes. This is a Galerkin reduction of the beam that keeps every nodal unknown
of the section, so the fields may differ between the nodes in sign, order and number and nothing is matched.
The first six fields are the rigid motions of the section, so a node carries
``[u, v, w, theta_x, theta_y, theta_z, c_7, ..., c_n]`` and supports and loads act on the first six as for
every beam.

**Tensors:** ``U_e`` (2n,) in the order of ``LinearGeneralisedModeBeamElement3D``: the 12 standard DOFs, then
the extra DOFs of node 1, then those of node 2; ``n`` is the mesh's number of fields per node, and a node with
fewer has zero columns whose DOFs are held (``unused_amplitudes``). ``d``, ``m`` (N, 2n) give ``U'`` and ``U``
at the element's middle.

**Weak forms:** ``K_e = L [d; m]^T [[K_xx, K_xs], [K_xs^T, K_ss]] [d; m]``, one point at the middle, on the
section provider's operators of the tapered station there: the terms with ``U`` are reduced, so the element does
not lock. ``M_e = int N^T M N dx`` by the two-point rule. Loads on the section's mesh: ``L m^T f`` and end
loads ``Phi_i^T f``.

**Kinematic consistency:** a rigid motion of the element must strain nothing. ``SectionSpan.rigid_energy`` is
checked when the element is built.

**Limits:** linear and straight; no precurvature, pretwist, wall loads, thermal loads or geometric stiffness. A
one-point rule does not see a field that alternates from node to node, so stresses at a node use ``U`` averaged
over its neighbours, and stresses in an element its middle (``section_state``).
"""

from __future__ import annotations

from typing import Tuple

import numpy as np

from onedfem.pre_processing.element_library.linear.beam.fosdt.mode_basis import LinearGeneralisedModeBeamElement3D
from onedfem.pre_processing.element_library.linear.beam.fosdt.section_field.section_span import (
    RIGID_TOLERANCE,
    SectionSpan,
)
from onedfem.pre_processing.element_library.linear.beam.fosdt.timoshenko import LinearTimoshenkoBeamElement3D


class LinearSectionFieldBeamElement3D(LinearGeneralisedModeBeamElement3D):
    """Beam on a ``SectionSpan`` per element (``element_dictionary["section_span_per_element"]``).

    ``element_dictionary["extra_dofs"]`` gives the fields per node after the six rigid motions, the same for
    every element and at least each span's.
    """

    needs_mode_basis = False
    needs_section_span = True        # built only on a SectionSpan
    supports_section_load = True
    element_type_name = "SectionField-3D"

    def __init__(self, **kwargs):
        LinearTimoshenkoBeamElement3D.__init__(self, **kwargs)        # not the mode-basis one: there is no basis here
        eid, ed = self.element_id, kwargs["element_dictionary"]
        spans = ed.get("section_span_per_element")
        span = None if spans is None else spans[self._element_index(ed)]
        if not isinstance(span, SectionSpan):
            raise ValueError(f"Element {eid}: LinearSectionFieldBeamElement3D needs a SectionSpan in "
                             "element_dictionary['section_span_per_element']")
        if self._wall_load_q is not None or self.thermal_load is not None or np.any(self._E_0_voigt):
            raise NotImplementedError(f"Element {eid}: wall loads, thermal loads and precurvature are not "
                                      "available for LinearSectionFieldBeamElement3D")
        self.span = span
        self.n_fields = self.dof_per_node
        if max(span.n_fields) > self.n_fields:
            raise ValueError(f"Element {eid}: {max(span.n_fields)} section fields, {self.n_fields} DOFs per node")
        rigid = span.rigid_energy(self.L)
        if rigid.max() > RIGID_TOLERANCE:
            raise ValueError(f"Element {eid}: rigid motion {int(rigid.argmax())} strains the element (relative energy "
                             f"{rigid.max():.1e}); build the station on the mean of the two ends' nodes, with their "
                             "difference over the length as taper rates")
        ends = np.zeros((2, span.station.size, self._n_dof))
        for k, Phi in enumerate((span.fields_1, span.fields_2)):
            ends[k][:, self._columns[:Phi.shape[1], k]] = Phi
        self._ends = ends
        self._d, self._m = (ends[1] - ends[0]) / self.L, 0.5 * (ends[0] + ends[1])
        self._T = np.eye(self._n_dof)
        self._section_line, self._section_ends = self._section_loads(ed)

    def _section_loads(self, element_dictionary: dict):
        """The loads on the section's nodes (``section_load.txt``'s key, R25) as given: they are projected on the
        fields in ``_wall_load_vector``, because each end has its own."""
        from onedfem.pre_processing.element_library.element_dictionary_keys import SECTION_LOAD_KEY

        per_element = element_dictionary.get(SECTION_LOAD_KEY)
        load = None if per_element is None else per_element[self._element_index(element_dictionary)]
        return (None, {}) if load is None else (load.line, dict(load.ends))

    def strain_operator(self, xi: float = 0.0) -> np.ndarray:
        """``[d; m]`` (2N, n_dof): ``[U'; U]`` at ``xi``."""
        return np.vstack([self._d, 0.5 * ((1 - xi) * self._ends[0] + (1 + xi) * self._ends[1])])

    def section_state(self, U_e: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """``U'`` and ``U`` (N,) at the element's middle, for the section provider's stresses."""
        U_e = np.asarray(U_e, dtype=np.float64).ravel()
        return self._d @ U_e, self._m @ U_e

    def element_stiffness_matrix(self):
        from onedfem.pre_processing.element_library.gauss_point_data import ElementObject, StiffnessGaussPointData

        self._assert_logging_ready()
        Ke = self.span.station.energy(self._d, self._m) * self.L
        N = self.interpolation(0.0)
        gauss = [StiffnessGaussPointData(xi=0.0, weight=2.0, B_matrix=np.eye(self._n_dof), D_matrix=Ke / self.L,
                                         jacobian=float(self.jacobian_determinant), shape_functions=N,
                                         shape_derivatives=np.zeros_like(N))]
        if self.logger_operator:
            self.logger_operator.log_text("stiffness", f"\n=== Element {self.element_id} {self.element_type_name} K_e {Ke.shape} ===")
            self.logger_operator.log_matrix("stiffness", Ke, {"name": "Element Stiffness Matrix"})
            self.logger_operator.flush("stiffness")
        return ElementObject(element_id=self.element_id, element_type=self.element_type_name, K_e=Ke,
                             gauss_data=gauss, integration_scheme="Gauss-Legendre, one point")

    def element_mass_matrix(self):
        from onedfem.pre_processing.element_library.gauss_point_data import MassObject

        self._assert_logging_ready()
        M = self.span.station.mass
        if M is None:
            raise ValueError(f"Element {self.element_id}: the section's operators carry no mass")
        M_e = np.zeros((self._n_dof, self._n_dof))
        for xi, w in zip(*np.polynomial.legendre.leggauss(2)):
            U = 0.5 * ((1 - xi) * self._ends[0] + (1 + xi) * self._ends[1])
            M_e += U.T @ np.asarray(M @ U) * (w * self.jacobian_determinant)
        return MassObject(element_id=self.element_id, element_type=self.element_type_name, M_e=0.5 * (M_e + M_e.T))

    def linear_geometric_stiffness_matrix(self, U_e: np.ndarray) -> np.ndarray:
        raise NotImplementedError(f"Element {self.element_id}: LinearSectionFieldBeamElement3D has no geometric "
                                  "stiffness yet")

    def _precurvature_equivalent_load(self) -> np.ndarray:
        return np.zeros(self._n_dof)

    def _wall_load_vector(self) -> np.ndarray:
        F = np.zeros(self._n_dof)
        if self._section_line is not None:
            F += self._m.T @ np.asarray(self._section_line) * self.L
        for end, f in self._section_ends.items():
            F += self._ends[int(end)].T @ np.asarray(f)
        return F
