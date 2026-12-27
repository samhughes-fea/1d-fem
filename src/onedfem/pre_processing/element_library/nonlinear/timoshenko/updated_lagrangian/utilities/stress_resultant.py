"""UL Timoshenko current-config stress resultants ``S = D eps``."""

from onedfem.pre_processing.element_library.nonlinear.euler_bernoulli import (
    EulerBernoulliUpdatedLagrangianStressResultantOperator as StressResultantOperator,
)

__all__ = ["StressResultantOperator"]
