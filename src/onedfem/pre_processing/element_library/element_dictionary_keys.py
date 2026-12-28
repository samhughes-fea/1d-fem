# pre_processing/element_library/element_dictionary_keys.py
"""Keys under which pre-processing puts per-element data in the element dictionary.

The elements read them; the modules that fill them in (``pre_processing.section_loads``,
``pre_processing.mode_basis_supports``) take them from here, so the elements import nothing
from those modules.
"""

__all__ = ["NODE_FRAMES_KEY", "SECTION_LOAD_KEY"]

#: ``{node_id: Q}``, the support frames of a mode-basis beam's nodes (``mode_basis_support.txt``)
NODE_FRAMES_KEY = "mode_basis_node_frames"
#: per element row, the loads on the section's nodes (``section_load.txt``, R25), or ``None``
SECTION_LOAD_KEY = "section_load_per_element"
