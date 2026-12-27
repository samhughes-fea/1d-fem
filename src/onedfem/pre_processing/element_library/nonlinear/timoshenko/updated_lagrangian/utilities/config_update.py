"""UL Timoshenko configuration update (same chord-push as UL Euler–Bernoulli)."""

from onedfem.pre_processing.element_library.nonlinear.euler_bernoulli import (
    EulerBernoulliUpdatedLagrangianConfigurationUpdateOperator as ConfigurationUpdateOperator,
)

__all__ = ["ConfigurationUpdateOperator"]
