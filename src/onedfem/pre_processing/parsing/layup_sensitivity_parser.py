# pre_processing/parsing/layup_sensitivity_parser.py
"""Parse ``layup_sensitivity.txt``: the ply parameters and responses of a sensitivity run.

Format::

    [Layup_Parameter]
    [laminate_id] [ply] [kind]
    1 5 angle
    1 5 thickness
    [Response]
    [type] [node_id] [dof] [mode]
    displacement 24 UZ -
    displacement 24 RX -
    compliance - - -
    frequency - - 1
    buckling - - 1
    strength - tsai_wu 50
    strength 3 exposure 100

- ``ply`` counts from 1 at the bottom of the laminate (as ``[ply]`` in ``laminate.txt``);
  ``kind`` is ``angle`` (derivative per degree) or ``thickness`` (per metre). A thickness
  holds the surface that ``laminate.txt`` names for its laminate (``[Laminate_Fixed_Surface]``).
- Responses: ``displacement`` (a nodal DOF ``UX`` ... ``RZ`` or ``Qk``) and ``compliance``
  (``F^T U``) in static jobs; ``frequency`` (mode number from 1, in Hz) in eigen jobs;
  ``buckling`` (the load factor of buckling mode number from 1) in linear buckling jobs.
- ``strength`` (static jobs with ``ply_strength.txt``): a KS aggregate
  ``f_max + ln(sum exp(rho (f_i - f_max))) / rho`` of the ply exposures at the Gauss points of
  one element (its id) or of every element (``-``), for one criterion (``max_stress``,
  ``tsai_wu``, ``hashin``, ``puck``), the section provider's default pair, maximum stress and
  Tsai-Wu (``exposure``), or all four (``exposure_all``), with aggregation parameter ``rho``
  (last column; it overestimates the largest exposure by at most ``ln(n) / rho``). Hashin and
  Puck switch failure modes: where the KS aggregate is dominated by a point near a switch,
  the job logs a warning, because the derivative is one-sided there.

Public API
----------
LAYUP_SENSITIVITY_FILE, Response, parse_layup_sensitivity_file, format_layup_sensitivity_file.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple

from onedfem.pre_processing.parsing.laminate_parser import parse_laminate_fixed_surfaces
from onedfem.sections import section_import

LAYUP_SENSITIVITY_FILE = "layup_sensitivity.txt"
RESPONSE_TYPES = ("displacement", "compliance", "frequency", "buckling", "strength")
#: criteria a ``strength`` response aggregates: one of the section provider's gradient criteria,
#: its default pair (``exposure``: maximum stress and Tsai-Wu) or all of them (``exposure_all``)
STRENGTH_CRITERIA = ("exposure", "exposure_all", "max_stress", "tsai_wu", "hashin", "puck")


@dataclass(frozen=True)
class Response:
    """A response of a sensitivity run (see the module docstring)."""

    type: str
    node_id: Optional[int] = None
    dof: Optional[str] = None
    mode: Optional[int] = None
    #: ``strength`` only: the KS aggregation parameter (``node_id`` is the element id or ``None``
    #: for all, ``dof`` the criterion)
    rho: Optional[float] = None

    def __post_init__(self) -> None:
        if self.type not in RESPONSE_TYPES:
            raise ValueError(f"response type must be one of {RESPONSE_TYPES}, got {self.type!r}")
        if self.type == "displacement" and (self.node_id is None or self.dof is None):
            raise ValueError("a displacement response needs a node_id and a dof")
        if self.type in ("frequency", "buckling") and (self.mode is None or self.mode < 1):
            raise ValueError(f"a {self.type} response needs a mode number from 1")
        if self.type == "strength":
            if self.dof not in STRENGTH_CRITERIA:
                raise ValueError(f"a strength response aggregates one of {STRENGTH_CRITERIA}, got {self.dof!r}")
            if self.rho is None or not self.rho > 0:
                raise ValueError("a strength response needs a positive KS parameter rho")

    @property
    def label(self) -> str:
        if self.type == "displacement":
            return f"{self.dof}@{self.node_id}"
        if self.type == "frequency":
            return f"f{self.mode}"
        if self.type == "buckling":
            return f"lambda{self.mode}"
        if self.type == "strength":
            where = "" if self.node_id is None else f"@e{self.node_id}"
            return f"KS{self.rho:g}.{self.dof}{where}"
        return "compliance"


def _opt(v: str, cast):
    return None if v == "-" else cast(v)


def parse_layup_sensitivity_file(path: str, laminate_path: Optional[str] = None
                                 ) -> Tuple[List[LayupParameter], List[Response]]:
    """Parameters and responses from ``path``; two empty lists when the file is absent.

    With ``laminate_path`` (the job's ``laminate.txt``, read when it exists) each thickness holds
    the surface that file names for its laminate (``[Laminate_Fixed_Surface]``), else its mid-plane."""
    LayupParameter = section_import("thin_walled", "LayupParameter")
    if not os.path.exists(path):
        return [], []
    with open(path, encoding="utf-8") as f:
        lines = [ln.split("#")[0].strip() for ln in f]
    lines = [ln for ln in lines if ln]
    held = (parse_laminate_fixed_surfaces(laminate_path)
            if laminate_path is not None and os.path.exists(laminate_path) else {})
    params: List[LayupParameter] = []
    responses: List[Response] = []
    block = None
    for ln in lines:
        low = ln.lower()
        if low == "[layup_parameter]":
            block = "p"
            continue
        if low == "[response]":
            block = "r"
            continue
        if ln.startswith("["):
            continue                                     # column header
        tok = ln.split()
        if block == "p":
            if len(tok) != 3:
                raise ValueError(f"{path}: a parameter row is [laminate_id] [ply] [kind], got {ln!r}")
            ply = int(tok[1])
            if ply < 1:
                raise ValueError(f"{path}: plies count from 1, got {ply}")
            lid, kind = int(tok[0]), tok[2].lower()
            surface = {"fixed_surface": held[lid]} if kind == "thickness" and lid in held else {}
            params.append(LayupParameter(lid, ply - 1, kind, **surface))
        elif block == "r":
            if len(tok) != 4:
                raise ValueError(f"{path}: a response row is [type] [node_id] [dof] [mode], got {ln!r}")
            if tok[0].lower() == "strength":
                responses.append(Response("strength", _opt(tok[1], int), tok[2].lower(), rho=float(tok[3])))
                continue
            responses.append(Response(tok[0].lower(), _opt(tok[1], int), _opt(tok[2], str.upper), _opt(tok[3], int)))
        else:
            raise ValueError(f"{path}: rows must follow [Layup_Parameter] or [Response]")
    return params, responses


def format_layup_sensitivity_file(params: Sequence[LayupParameter], responses: Sequence[Response]) -> str:
    """The text of ``layup_sensitivity.txt`` for ``params`` and ``responses``.

    The surface a thickness holds is the laminate's, in ``laminate.txt``
    (``[Laminate_Fixed_Surface]``), so a parameter that names one is refused here."""
    named = [p.label for p in params if getattr(p, "fixed_surface", "mid-plane") != "mid-plane"]
    if named:
        raise ValueError(f"{', '.join(named)}: layup_sensitivity.txt does not hold a fixed_surface; name it in "
                         "laminate.txt's [Laminate_Fixed_Surface] block (format_laminate_file(fixed_surfaces=))")
    out = ["[Layup_Parameter]", "[laminate_id] [ply] [kind]"]
    out += [f"{p.laminate_id} {p.ply + 1} {p.kind}" for p in params]
    out += ["[Response]", "[type] [node_id] [dof] [mode]"]
    for r in responses:
        f = lambda v: "-" if v is None else str(v)  # noqa: E731
        last = f"{r.rho:g}" if r.type == "strength" else f(r.mode)
        out.append(f"{r.type} {f(r.node_id)} {f(r.dof)} {last}")
    return "\n".join(out) + "\n"
