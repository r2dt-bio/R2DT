"""The molecule as the layout sees it: nucleotides, helices, stacks, symmetry."""

from __future__ import annotations

from dataclasses import dataclass, field

from utils.layout3d.helices import Stack, Stem
from utils.layout3d.structure import Structure
from utils.layout3d.symmetry import Symmetry


@dataclass
class Model:
    """Everything known about the molecule before its single strands are drawn.

    ``stems`` grows when symmetry copies of stacks are made; ``stacks`` is
    replaced by the tiled ring for symmetric layouts.  ``connections`` lists
    the backbone links between consecutive helix nucleotides of a chain as
    (nt, next helix nt, nucleotides between).
    """

    mol: Structure
    stems: list[Stem]
    stacks: list[Stack]
    partner: dict[int, int]
    sym: Symmetry | None = None
    connections: list = field(default_factory=list)
