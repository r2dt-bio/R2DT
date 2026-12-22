"""The layout pipeline: 3D structure -> helices -> stacks -> view -> ladders -> strands."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np

from utils.layout3d.constants import KISS_MAX_BP
from utils.layout3d.drawing import Drawing
from utils.layout3d.export import layout_dict, write_layout_json, write_thumbnail
from utils.layout3d.helices import (
    Stem,
    build_stacks,
    find_coaxial,
    find_stems,
    kissing_duplexes,
    layout_stack_local,
    stem_geometry,
)
from utils.layout3d.metrics import drawn_crossings, faithfulness
from utils.layout3d.model import Model
from utils.layout3d.placement import choose_view, place, place_cn_tiled
from utils.layout3d.render import render
from utils.layout3d.repair import draw_loops
from utils.layout3d.structure import Structure
from utils.layout3d.symmetry import Symmetry, detect_symmetry


@dataclass
class LayoutOptions:
    """How to lay out a structure.

    ``names`` renames helices: (name, first, last) names the helix with a
    nucleotide numbered first..last.  ``mode`` applies to Cn assemblies: a
    ring of protomer tiles ("tiled") or one projection down the axis ("axial").
    ``stacking`` is an FR3D ``*_stacking.txt`` (FR3D base pairs only).
    """

    chains: set[str] | None = None
    names: list[tuple[str, int, int]] | None = None
    symmetry: bool = True
    mode: str = "tiled"
    stacking: str | None = None
    verbose: bool = False


@dataclass
class LayoutResult:  # pylint: disable=too-many-instance-attributes
    """A finished layout: the model, the drawing and its metrics."""

    model: Model
    helices: list[Stem]
    drawing: Drawing
    pos: dict[int, np.ndarray]  # nt -> drawing coordinates
    arrows: list[tuple[int, int]]  # backbone steps drawn as connectors
    metrics: dict = field(default_factory=dict)
    projector: Callable | None = (
        None  # 3D point -> drawing coordinates, as first projected
    )
    view: np.ndarray | None = None  # (2, 3): the 3D directions drawn as +x and +y


def name_helices(mol: Structure, helices: list[Stem], sym: Symmetry | None, names=None):
    """P1, P2, ... in 5'->3' order (per first chain, for oligomers), then any given names."""
    if sym:
        first_chain = next(
            ch for ch in sym.tile if sym.tile[ch] == 0 and sym.role[ch] == 0
        )
    else:
        first_chain = mol.chains[0]
    q = 1
    for st in sorted(helices, key=lambda s: s.bps[0][0]):
        if mol.res[st.bps[0][0]].chain == first_chain or not sym:
            st.name = f"P{q}"
            q += 1
    if not names:
        return
    for st in helices:
        if mol.res[st.bps[0][0]].chain != first_chain:
            continue
        for i, j in st.bps:
            ni, nj = mol.res[i].num, mol.res[j].num
            hit = [nm for nm, a, b in names if a <= ni <= b or a <= nj <= b]
            if hit:
                st.name = hit[0]
                break


def helix_connections(mol: Structure, in_helix: set[int]) -> list[tuple[int, int, int]]:
    """Consecutive helix nucleotides of each chain: (nt, next helix nt, nts between)."""
    connections = []
    for ch in mol.chains:
        last = None
        for i in (r.idx for r in mol.res if r.chain == ch):
            if i in in_helix:
                if last is not None:
                    connections.append((last, i, mol.seq_gap(last, i) or 0))
                last = i
    return connections


def build_model(mol: Structure, options: LayoutOptions) -> tuple[Model, list[Stem]]:
    """Stems, coaxial stacks with their ladders, symmetry and helix names."""
    stems, partner = find_stems(mol)
    for st in stems:
        stem_geometry(mol, st)
    helices = [st for st in stems if len(st.bps) >= 2]
    kisses = kissing_duplexes(mol, helices, KISS_MAX_BP)  # drawn as pair lines
    helices = [st for st in helices if st.sid not in kisses]
    in_helix = {x for st in helices for bp in st.bps for x in bp}
    stacks = build_stacks(stems, helices, find_coaxial(mol, helices))
    for k in stacks:
        layout_stack_local(mol, stems, k, in_helix)
    sym = detect_symmetry(mol) if options.symmetry else None
    name_helices(mol, helices, sym, options.names)
    model = Model(mol, stems, stacks, partner, sym, helix_connections(mol, in_helix))
    return model, helices


def compute_layout(structure, annotation, options: LayoutOptions | None = None):
    """Lay out one structure file; returns a :class:`LayoutResult`."""
    options = options or LayoutOptions()
    mol = Structure(structure, annotation, options.chains, options.stacking)
    if not mol.res:
        where = (
            f" chains {','.join(sorted(options.chains))} of" if options.chains else ""
        )
        raise ValueError(f"No nucleotides with coordinates in{where} {structure}")
    return layout_structure(mol, options)


def layout_structure(mol: Structure, options: LayoutOptions) -> LayoutResult:
    """Lay out an already loaded structure; returns a :class:`LayoutResult`."""
    model, helices = build_model(mol, options)
    sym = model.sym
    tiled = sym is not None and (options.mode == "tiled" or sym.dihedral)
    symmap = None
    if tiled:  # a Dn cage has no single axial view
        _, projector, symmap = place_cn_tiled(model)
    else:
        _, projector = place(model, model.stacks, choose_view(model.stacks, sym), sym)
    dr = draw_loops(model, sym if symmap else None, symmap, verbose=options.verbose)
    pos = dr.all_xy()
    dmin, arrows = dr.check()
    metrics = {
        "nucleotides": len(mol.res),
        "helices": len(helices),
        "stacks": len(model.stacks),
        "symmetry": sym.label if sym else "",
        "min_spacing": round(float(dmin), 3),
        "connectors": len(arrows),
        "crossings": int(drawn_crossings(model, pos, arrows)),
    }
    faithful, view = faithfulness(model, pos)
    metrics.update(faithful)
    if tiled or not model.stacks:  # no single projection behind the drawing
        view = None
    elif view is None:  # too few helices to fit one: the view it was built in
        view = projector_axes(projector)
    return LayoutResult(model, helices, dr, pos, arrows, metrics, projector, view)


def projector_axes(projector: Callable) -> np.ndarray:
    """(2, 3) unit vectors: the 3D directions a projector draws as +x and +y."""
    origin = projector(np.zeros(3))
    axes = np.array([projector(axis) - origin for axis in np.eye(3)]).T
    return axes / np.linalg.norm(axes, axis=1)[:, None]


def write_outputs(result: LayoutResult, svg=None, thumb=None, json_path=None, title=""):
    """Write the diagram (.svg, or .png plus .svg), thumbnail and layout JSON."""
    model, pos, arrows = result.model, result.pos, result.arrows
    if svg:
        render(model, pos, arrows, str(svg), title)
    if thumb:
        write_thumbnail(model, pos, arrows, thumb)
    if json_path:
        layout = layout_dict(model, pos, arrows, result.metrics, result.view)
        write_layout_json(layout, json_path)


def summary(result: LayoutResult, title: str) -> list[str]:
    """Human-readable lines: counts and readability, then one line per stack."""
    m = result.metrics
    lines = [
        f"{title}: {m['nucleotides']} nt, {m['helices']} helices -> {m['stacks']} coaxial "
        f"stacks; symmetry={m['symmetry'] or 'none'}; min spacing {m['min_spacing']:.2f}; "
        f"{m['connectors']} connectors; {m['crossings']} backbone/rung crossings"
    ]
    stems = result.model.stems
    for k in result.model.stacks:
        names = "/".join(stems[s].name or f"s{s}" for s, _ in k.items)
        lines.append(
            f"   stack {k.kid}: {names:24s} len={k.length:5.1f} "
            f"in-plane={k.inplane:.2f} owner={k.owner}"
        )
    return lines
