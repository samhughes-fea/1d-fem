"""Deprecated terminology placeholder for removed `onedfem.processing.modal` shims.

Use [`onedfem.processing.spectral`](../spectral/__init__.py) for the shared eigen+buckling staged backend,
[`onedfem.processing.eigen`](../eigen/__init__.py) for eigen assembly/BC helpers, and
[`onedfem.processing.buckling`](../buckling/__init__.py) for linear buckling kernels.

The term *modal* remains valid for results concepts such as mode shapes or modal superposition,
but it is no longer the canonical processing package name.
"""

__all__ = ["REPLACED_BY"]

#: Where the contents of the removed modules live now: old module name to new package.
REPLACED_BY: dict[str, str] = {
    "onedfem.processing.modal.assembly": "onedfem.processing.eigen",
    "onedfem.processing.modal.boundary_conditions": "onedfem.processing.eigen",
    "onedfem.processing.modal.buckling": "onedfem.processing.buckling",
}
