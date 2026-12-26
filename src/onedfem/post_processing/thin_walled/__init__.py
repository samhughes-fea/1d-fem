"""Post-processing for thin-walled sections (wall and ply stresses)."""

from .element_recovery import element_wall_stress
from .wall_stresses import MANY_WALLS, write_wall_stresses

# Inner names, for this repository's other directories (docs/d/D4_testing.md, section 12).
__all__ = [
    "MANY_WALLS", "element_wall_stress", "write_wall_stresses",
]
