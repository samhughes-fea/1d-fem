"""UL Timoshenko current-chord strain ``eps = B U_e``."""

from onedfem.pre_processing.element_library.nonlinear.euler_bernoulli import (
    EulerBernoulliUpdatedLagrangianCurrentConfigurationStrainOperator as CurrentConfigurationStrainOperator,
)

__all__ = ["CurrentConfigurationStrainOperator"]
