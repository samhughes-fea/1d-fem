# processing\static\results\compute_secondary\secondary_results_orchestrator.py

"""
Secondary Results Orchestrator

Computes derived field quantities (strain, stress, energy density) using
cached Gauss point formulation data from element computation phase.

This eliminates the need to recompute shape functions and B matrices,
improving performance and ensuring exact consistency with stiffness computation.
"""

import numpy as np
from pathlib import Path
from typing import Optional
import logging

from onedfem.processing.static.results.containers import (
    SecondaryResultSet,
    GaussianResults,
    NodalResults,
    FormulationResultSet
)
from onedfem.post_processing import axis_point


def _gauss_axis_point(element, xi: float) -> np.ndarray:
    """Physical axis coordinates (3,) of ``element`` at natural coordinate ``xi``."""
    return np.asarray(axis_point(element, xi), dtype=np.float64).reshape(3)


class SecondaryResultsOrchestrator:
    """
    Orchestrates computation of secondary results using cached formulation data.
    
    Leverages Gauss-level caching from FormulationResultSet to compute:
    - Strains at Gauss points
    - Stresses at Gauss points
    - Strain energy density at Gauss points
    - Nodal interpolations (optional)
    """
    
    def __init__(
        self,
        *,
        elements,
        grid_dictionary,
        element_dictionary,
        material_dictionary,
        section_dictionary,
        global_displacement: np.ndarray,
        formulation_cache: FormulationResultSet,
        job_results_dir: Optional[Path] = None,
        large_displacement: bool = False,
    ):
        """
        Parameters
        ----------
        elements : list
            List of element objects
        grid_dictionary : dict
            Node/grid data
        element_dictionary : dict
            Element connectivity data
        material_dictionary : dict
            Material properties
        section_dictionary : dict
            Cross-section properties
        global_displacement : np.ndarray
            Global displacement vector
        formulation_cache : FormulationResultSet
            Cached element formulation data with Gauss point information
        job_results_dir : Path, optional
            Directory for logging
        large_displacement : bool
            ``global_displacement`` is the state of a nonlinear solution: elements that take their own
            rigid motion out (``gauss_point_states``) give their strains themselves
        """
        self.elements = elements
        self.grid_dictionary = grid_dictionary
        self.element_dictionary = element_dictionary
        self.material_dictionary = material_dictionary
        self.section_dictionary = section_dictionary
        self.U_global = global_displacement.reshape(-1)
        self.formulation_cache = formulation_cache
        self.job_results_dir = Path(job_results_dir) if job_results_dir else None
        self.large_displacement = large_displacement
        #: elements of a nonlinear state that could not give their own strains and got ``B U`` (PP-007)
        self.linear_strain_elements: list = []
        self.logger = self._init_logging()
    
    def _init_logging(self):
        """Initialize logger with optional file output."""
        logger = logging.getLogger(f"SecondaryResultsOrchestrator.{id(self)}")
        logger.handlers.clear()
        logger.setLevel(logging.DEBUG)
        logger.propagate = False
        
        if self.job_results_dir:
            logs_dir = self.job_results_dir.parent / "logs"
            logs_dir.mkdir(parents=True, exist_ok=True)
            log_path = logs_dir / "SecondaryResultsOrchestrator.log"
            
            try:
                file_handler = logging.FileHandler(log_path, mode="w", encoding="utf-8")
                file_handler.setFormatter(logging.Formatter(
                    "%(asctime)s [%(levelname)s] %(message)s"
                ))
                logger.addHandler(file_handler)
            except Exception as e:
                print(f"⚠️ Failed to create log file for SecondaryResultsOrchestrator: {e}")
        
        stream_handler = logging.StreamHandler()
        stream_handler.setLevel(logging.INFO)
        logger.addHandler(stream_handler)
        
        return logger
    
    def compute_all(self) -> SecondaryResultSet:
        """
        Compute all secondary results using cached Gauss data.
        
        Returns
        -------
        SecondaryResultSet
            Container with Gaussian and nodal results
        """
        self.logger.info("🔬 Computing secondary results from cached formulation data...")
        
        gaussian_results = self.compute_gaussian_results()
        nodal_results = self.compute_nodal_results(gaussian_results)
        
        return SecondaryResultSet(
            gaussian_results=gaussian_results,
            nodal_results=nodal_results
        )
    
    def compute_gaussian_results(self) -> GaussianResults:
        """
        Compute strain, stress, and energy density at Gauss points using cached B and D matrices.
        
        Returns
        -------
        GaussianResults
            Field quantities at Gauss integration points
        """
        self.logger.info("  Computing Gaussian field quantities...")
        
        strains_all = []
        stresses_all = []
        energy_all = []
        coords_all = []
        weights_all = []
        points = []

        for elem_obj in self.formulation_cache.element_objects:
            elem_id = elem_obj.element_id
            element = self.elements[elem_id]
            
            # Extract element displacement from global
            dof_indices = element.assemble_global_dof_indices()
            U_e = self.U_global[dof_indices]
            
            # Compute at each Gauss point using cached data
            elem_strains = []
            elem_stresses = []
            elem_energy = []
            elem_coords = []
            elem_weights = []
            # a thermal or moisture load's free strain carries no stress (thermal_load.txt)
            thermal = getattr(element, "thermal_load", None) is not None
            # an element that turns gives its own state: B on its total displacements is not a strain (PP-007)
            own = element.gauss_point_states(U_e, elem_obj.gauss_data) if (
                self.large_displacement and hasattr(element, "gauss_point_states")) else None
            if own is None and self.large_displacement and hasattr(element, "internal_force_vector"):
                self.linear_strain_elements.append(elem_id)
            
            for k, gp in enumerate(elem_obj.gauss_data):
                xi = float(getattr(gp, "xi", np.nan))
                weight = float(getattr(gp, "weight", np.nan))
                points.append((elem_id, k, xi, weight))
                elem_coords.append(_gauss_axis_point(element, xi))
                elem_weights.append(weight)
                if own is not None:
                    strain, stress, energy_density = own[k]
                else:
                    # Use cached B and D matrices - no shape function recomputation!
                    strain = gp.B_matrix @ U_e
                    elastic = strain - element.thermal_strain(strain.size) if thermal else strain
                    stress = gp.D_matrix @ elastic
                    energy_density = 0.5 * (elastic.T @ stress)
                
                elem_strains.append(strain)
                elem_stresses.append(stress)
                elem_energy.append(float(energy_density))
            
            strains_all.append(elem_strains)
            stresses_all.append(elem_stresses)
            energy_all.append(elem_energy)
            coords_all.append(
                np.vstack(elem_coords) if elem_coords else np.zeros((0, 3), dtype=np.float64)
            )
            weights_all.append(np.asarray(elem_weights, dtype=np.float64))
        
        self.logger.info(f"  ✅ Computed results for {len(strains_all)} elements")
        
        return GaussianResults(
            gauss_coords=coords_all,
            gauss_weights=weights_all,
            gauss_points=points,
            strain=strains_all,
            stress=stresses_all,
            internal_energy_density=energy_all
        )
    
    def compute_nodal_results(self, gaussian_results: GaussianResults) -> NodalResults:
        """
        Interpolate Gaussian results to nodes using shape function extrapolation.
        
        Parameters
        ----------
        gaussian_results : GaussianResults
            Field quantities at Gauss points
        
        Returns
        -------
        NodalResults
            Field quantities interpolated to nodes
        """
        self.logger.info("  Computing nodal field quantities...")
        
        from onedfem.processing.static.results.compute_secondary.nodal_result_projector import (
            NodalResultProjector
        )
        
        # Project Gaussian results to nodes
        projector = NodalResultProjector(
            elements=self.elements,
            element_dictionary=self.element_dictionary,
            grid_dictionary=self.grid_dictionary,
            gaussian_results=gaussian_results,
            formulation_cache=self.formulation_cache
        )
        
        nodal_results = projector.project()
        
        return nodal_results
