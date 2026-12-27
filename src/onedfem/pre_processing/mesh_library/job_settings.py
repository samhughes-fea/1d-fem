"""Settings text that the job writers of this package and the blade adapters share."""

__all__ = ["NONLINEAR_SETTINGS"]

#: default settings of a corotational blade: nonlinear static, the load in ten increments
NONLINEAR_SETTINGS = ("[Simulation]\n[Type]\nstatic_nonlinear\n\n[Newton]\ntolerance = 1e-6\n"
                      "relative_tolerance = 1e-8\nrelative_reference = first_residual\nmax_iterations = 40\n"
                      "tolerance_delta_u = 1e-12\n\n[Solver]\ntype = direct\ntolerance = 1e-12\n\n"
                      "[Nonlinear]\nnum_increments = 10\nline_search = false\n")
