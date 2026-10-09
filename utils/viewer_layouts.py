"""
Alternative 2D layouts for the 2D+3D viewers.

A viewer panel numbers its nucleotides 1..N (its *label space*).  Base pairs,
LBN rows, scores, 3D links and workstation edits are all keyed by those
labels, so a layout is just one position per label.  ``api.json`` carries the
default layout; every other layout is a small ``api.<id>.json`` next to it
that holds only what differs (``svg_paths``, ``dimensions`` and, optionally,
``connectors`` and ``backbone_breaks``).  The viewer merges it over
``api.json`` when that layout is selected.

Only the 3D-informed layout (``utils.layout3d``) is provided for now.
"""

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from rich import print as rprint

from utils import viewer_export

DEFAULT_LAYOUT_ID = "auto"
LAYOUT3D_ID = "3d"
LAYOUT3D_LABEL = "3D-informed"
# Above this size the layout is too slow and too busy to be useful.
LAYOUT3D_MAX_NT = 4000
# Sources of rRNA templates, as ``draw`` names them in metadata.tsv. An RNA
# drawn on one of them gets no 3D-informed layout: the template is the diagram
# people know, and a 3D layout of an rRNA is too busy to read.
RRNA_TEMPLATE_SOURCES = ("CRW", "RiboVision")
LAYOUT3D_TIMEOUT = 120  # seconds
# One layout3d unit is one backbone step; R2DT diagrams use ~25 px per step.
UNIT_PX = 25.0
MARGIN = 2.0  # layout3d units around the diagram

Key = Tuple[str, int, str]  # (auth chain, auth number, insertion code)
Point = Tuple[float, float]

_REPO = Path(__file__).resolve().parents[1]


# ---------------------------------------------------------------------------
# The list of layouts a viewer panel offers
# ---------------------------------------------------------------------------


def layout_file(layout_id: str) -> str:
    """File holding a layout's coordinates, next to ``api.json``."""
    if layout_id == DEFAULT_LAYOUT_ID:
        return "api.json"
    return f"api.{layout_id}.json"


def layout_entry(layout_id: str, label: str, **extra) -> dict:
    """One entry of a panel's ``layouts`` list."""
    return {"id": layout_id, "label": label, "file": layout_file(layout_id), **extra}


def default_layout_label(template: Optional[str] = None) -> str:
    """Name of the default layout: the matched template, or template-free."""
    return f"R2DT template ({template})" if template else "Template-free"


def set_variant(
    folder: Path, variant: Optional[dict], layout_id: str = LAYOUT3D_ID
) -> bool:
    """Write a layout's coordinates next to ``api.json`` in ``folder``.

    With no ``variant`` a file left by an earlier run is removed instead, so
    the folder never offers a layout that does not belong to its ``api.json``.
    Returns whether the folder now has this layout.
    """
    target = Path(folder) / layout_file(layout_id)
    if variant is None:
        target.unlink(missing_ok=True)
        return False
    target.write_text(json.dumps(variant))
    return True


# ---------------------------------------------------------------------------
# Residue keys of a label space
# ---------------------------------------------------------------------------


def unit_key(unit_id: Optional[str]) -> Optional[Key]:
    """(chain, number, insertion code) of an FR3D unit id, as layout3d reads it."""
    if not unit_id:
        return None
    parts = unit_id.split("|")
    if len(parts) < 5:
        return None
    try:
        number = int(parts[4])
    except ValueError:
        return None
    icode = parts[7].strip() if len(parts) > 7 else ""
    return parts[2], number, icode


def single_chain_keys(
    unit_id_to_position: Optional[Dict[str, int]],
    resolved_mask: Optional[List[bool]],
    n_full: int,
) -> List[Optional[Key]]:
    """Residue key of every label of a single-chain viewer (None if unresolved).

    ``unit_id_to_position`` maps unit ids to 0-based positions among the
    resolved residues; ``resolved_mask`` places those on the full sequence.
    """
    keys: List[Optional[Key]] = [None] * n_full
    if resolved_mask is None:
        resolved_to_full = list(range(n_full))
    else:
        resolved_to_full = [i for i, ok in enumerate(resolved_mask) if ok]
    for unit_id, position in (unit_id_to_position or {}).items():
        if 0 <= position < len(resolved_to_full):
            full = resolved_to_full[position]
            if 0 <= full < n_full:
                keys[full] = unit_key(unit_id)
    return keys


# ---------------------------------------------------------------------------
# Running layout3d
# ---------------------------------------------------------------------------


def _note(message: str, quiet: bool) -> None:
    if not quiet:
        rprint(f"[yellow]3D-informed layout skipped: {message}[/yellow]")


# pylint: disable=too-many-arguments,too-many-positional-arguments
def run_layout3d(
    structure,
    basepairs,
    out_dir,
    prefix: str,
    chains: Optional[Iterable[str]] = None,
    n_nt: Optional[int] = None,
    timeout: int = LAYOUT3D_TIMEOUT,
    quiet: bool = False,
) -> Optional[dict]:
    """Lay out a structure with ``python -m utils.layout3d``.

    Runs in a subprocess so that a slow layout can be stopped and a missing
    dependency cannot break the caller.  Writes ``PREFIX.svg``,
    ``PREFIX.thumb.svg`` and ``PREFIX.json`` to ``out_dir`` and returns the
    layout JSON, or None when the layout was skipped or failed.
    """
    if n_nt is not None and n_nt > LAYOUT3D_MAX_NT:
        _note(f"{n_nt} nt is above the {LAYOUT3D_MAX_NT} nt limit", quiet)
        return None
    basepairs = Path(basepairs)
    if not basepairs.is_file() or not basepairs.read_text().strip():
        _note("no FR3D base-pair annotation", quiet)
        return None
    out_dir = Path(out_dir)
    cmd = [
        sys.executable,
        "-m",
        "utils.layout3d",
        str(Path(structure).resolve()),
        str(out_dir.resolve()),
        "--basepairs",
        str(basepairs.resolve()),
        "--prefix",
        prefix,
        "--quiet",
    ]
    chains = [c for c in (chains or []) if c]
    if chains:
        cmd += ["--chains", ",".join(chains)]
    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
            cwd=_REPO,
        )
    except subprocess.TimeoutExpired:
        _note(f"no layout after {timeout} s", quiet)
        return None
    result = out_dir / f"{prefix}.json"
    if proc.returncode != 0 or not result.is_file():
        lines = (proc.stderr or proc.stdout).strip().splitlines()
        _note(lines[-1] if lines else "layout3d failed", quiet)
        return None
    if not quiet:
        rprint(f"[green]3D-informed layout: {out_dir / (prefix + '.svg')}[/green]")
    return json.loads(result.read_text())


def turn_view(layout: Optional[dict], rotation) -> Optional[dict]:
    """``layout`` with its view turned along with the structure.

    The compare viewer shows a model superposed on the reference, ``shown =
    model @ rotation + shift`` (row vectors), while the model's own layout is
    made from the coordinates of the model file: its view has to turn too.
    With no ``rotation`` (the model is shown as it is) nothing changes.
    """
    view = (layout or {}).get("view")
    if rotation is None or not view:
        return layout
    turned = {
        axis: [
            round(sum(float(vector[k]) * float(rotation[k][j]) for k in range(3)), 5)
            for j in range(3)
        ]
        for axis, vector in view.items()
    }
    return {**layout, "view": turned}


# ---------------------------------------------------------------------------
# Placing labels that the layout does not cover
# ---------------------------------------------------------------------------


class _Occupied:
    """Points already drawn, on a grid, to count what a new point would hit."""

    def __init__(self, points: Iterable[Point]):
        self.cells: Dict[Tuple[int, int], List[Point]] = {}
        for point in points:
            self.add(point)

    @staticmethod
    def _cell(point: Point) -> Tuple[int, int]:
        return math.floor(point[0]), math.floor(point[1])

    def add(self, point: Point) -> None:
        """Mark a point as drawn."""
        self.cells.setdefault(self._cell(point), []).append(point)

    def hits(self, points: Iterable[Point], radius: float = 0.9) -> int:
        """How many of ``points`` lie within ``radius`` of a drawn point."""
        count = 0
        for point in points:
            cx, cy = self._cell(point)
            near = (
                other
                for dx in (-1, 0, 1)
                for dy in (-1, 0, 1)
                for other in self.cells.get((cx + dx, cy + dy), ())
            )
            if any(math.dist(point, other) < radius for other in near):
                count += 1
        return count


def _unit(vector: Point, fallback: Point = (1.0, 0.0)) -> Point:
    length = math.hypot(*vector)
    if length < 1e-9:
        return fallback
    return vector[0] / length, vector[1] / length


def _step_angle(chord: float, steps: int) -> float:
    """Angle between neighbours when ``steps`` unit chords span ``chord`` on a circle."""
    low, high = 1e-9, 2 * math.pi / steps
    for _ in range(60):
        mid = (low + high) / 2
        if math.sin(steps * mid / 2) / math.sin(mid / 2) > chord:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def arc_between(start: Point, end: Point, count: int, side: int) -> List[Point]:
    """``count`` points from ``start`` to ``end`` on an arc, neighbours one unit apart.

    The arc bulges to the left (``side`` = 1) or right (-1) of the chord.  When
    the chord is too long for unit steps the points are spread on a straight
    line instead.
    """
    chord = math.dist(start, end)
    steps = count + 1
    if chord >= 0.98 * steps:
        return [
            (
                start[0] + (end[0] - start[0]) * j / steps,
                start[1] + (end[1] - start[1]) * j / steps,
            )
            for j in range(1, count + 1)
        ]
    step = _step_angle(chord, steps)
    half = steps * step / 2
    radius = 0.5 / math.sin(step / 2)
    along = _unit((end[0] - start[0], end[1] - start[1]))
    normal = (-along[1] * side, along[0] * side)
    reach = radius * math.cos(half)
    centre = (
        (start[0] + end[0]) / 2 - normal[0] * reach,
        (start[1] + end[1]) / 2 - normal[1] * reach,
    )
    points = []
    for j in range(1, count + 1):
        theta = -half + j * step
        sin, cos = math.sin(theta), math.cos(theta)
        points.append(
            (
                centre[0] + radius * (sin * along[0] + cos * normal[0]),
                centre[1] + radius * (sin * along[1] + cos * normal[1]),
            )
        )
    return points


def _tail(anchor: Point, direction: Point, count: int) -> List[Point]:
    """``count`` points leaving ``anchor`` in a straight line, one unit apart."""
    return [
        (anchor[0] + direction[0] * j, anchor[1] + direction[1] * j)
        for j in range(1, count + 1)
    ]


def _best(candidates: List[List[Point]], occupied: _Occupied, centre: Point):
    """The candidate that hits the fewest drawn points; ties go outwards."""

    def score(points):
        mid = points[len(points) // 2]
        return occupied.hits(points), -math.dist(mid, centre)

    return min(candidates, key=score)


def fill_segment(
    positions: List[Optional[Point]],
    first: int,
    last: int,
    occupied: _Occupied,
    centre: Point,
) -> bool:
    """Place the labels ``first..last`` (one chain) that have no position yet.

    A gap between two placed labels becomes an arc between them; labels before
    the first or after the last placed one leave it in a straight line.
    Returns False when no label of the segment is placed.
    """
    placed = [i for i in range(first, last + 1) if positions[i] is not None]
    if not placed:
        return False

    def put(indices, points):
        for index, point in zip(indices, points):
            positions[index] = point
            occupied.add(point)

    for left, right in zip(placed, placed[1:]):
        count = right - left - 1
        if count:
            start, end = positions[left], positions[right]
            arcs = [arc_between(start, end, count, side) for side in (1, -1)]
            put(range(left + 1, right), _best(arcs, occupied, centre))

    for anchor, neighbour, indices in (
        (placed[0], placed[1:2], range(placed[0] - 1, first - 1, -1)),
        (placed[-1], placed[-2:-1], range(placed[-1] + 1, last + 1)),
    ):
        if not indices:
            continue
        here = positions[anchor]
        outwards = _unit((here[0] - centre[0], here[1] - centre[1]))
        directions = [
            outwards,
            (-outwards[1], outwards[0]),
            (outwards[1], -outwards[0]),
        ]
        if neighbour and math.dist(here, positions[neighbour[0]]) < 3:
            there = positions[neighbour[0]]
            directions.append(_unit((here[0] - there[0], here[1] - there[1])))
        tails = [_tail(here, direction, len(indices)) for direction in directions]
        put(indices, _best(tails, occupied, centre))
    return True


def _cell_grid(positions: List[Point]) -> Dict[Tuple[int, int], List[int]]:
    cells: Dict[Tuple[int, int], List[int]] = {}
    for index, (x, y) in enumerate(positions):
        cells.setdefault((math.floor(x), math.floor(y)), []).append(index)
    return cells


def _push(index: int, positions: List[Point], cells, free, clearance: float) -> Point:
    """How far point ``index`` must move to clear its neighbours."""
    x, y = positions[index]
    near = (
        other
        for dx in (-1, 0, 1)
        for dy in (-1, 0, 1)
        for other in cells.get((math.floor(x) + dx, math.floor(y) + dy), ())
        if other != index
    )
    push_x = push_y = 0.0
    for other in near:
        ox, oy = positions[other]
        gap = math.hypot(x - ox, y - oy)
        if gap >= clearance:
            continue
        # two points on one spot part along a fixed direction
        away = _unit((x - ox, y - oy), (1.0, 0.0) if index > other else (-1.0, 0.0))
        share = 0.5 if other in free else 1.0
        push_x += away[0] * (clearance - gap) * share
        push_y += away[1] * (clearance - gap) * share
    return push_x, push_y


def spread(positions: List[Point], movable: Sequence[int], clearance: float = 0.95):
    """Move the ``movable`` points off anything closer than ``clearance``.

    The arcs and tails of :func:`fill_segment` are drawn without looking at
    what is already there, so a few of their points can land on a neighbour.
    The points of the layout itself never move.
    """
    free = set(movable)
    for _ in range(60):
        cells = _cell_grid(positions)
        moved = False
        for index in movable:
            push = _push(index, positions, cells, free, clearance)
            if push != (0.0, 0.0):
                positions[index] = (
                    positions[index][0] + push[0],
                    positions[index][1] + push[1],
                )
                moved = True
        if not moved:
            break


# ---------------------------------------------------------------------------
# layout3d coordinates in a panel's label space
# ---------------------------------------------------------------------------


def _segments(chain_ids: Optional[Sequence], count: int) -> List[Tuple[int, int]]:
    """(first, last) label index of every chain, in label order."""
    if not chain_ids:
        return [(0, count - 1)]
    segments = []
    start = 0
    for index in range(1, count + 1):
        if index == count or chain_ids[index] != chain_ids[start]:
            segments.append((start, index - 1))
            start = index
    return segments


def _to_pixels(points: List[Point]) -> Tuple[List[Point], Dict[str, float]]:
    """Viewer coordinates (y down, pixels) and the canvas size."""
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    left, top = min(xs) - MARGIN, max(ys) + MARGIN
    pixels = [
        (round((x - left) * UNIT_PX, 2), round((top - y) * UNIT_PX, 2))
        for x, y in points
    ]
    size = {
        "width": round((max(xs) + MARGIN - left) * UNIT_PX, 2),
        "height": round((top - (min(ys) - MARGIN)) * UNIT_PX, 2),
    }
    return pixels, size


def layout3d_variant(
    layout: Optional[dict],
    keys: Sequence[Optional[Key]],
    chain_ids: Optional[Sequence] = None,
) -> Optional[dict]:
    """The 3D-informed layout of a panel, as an ``api.3d.json`` payload.

    ``layout`` is a layout3d JSON, ``keys`` the residue key of every label
    (None for a residue without coordinates) and ``chain_ids`` the chain of
    every label of a multi-chain panel.  Labels the layout does not cover are
    placed between their neighbours (see :func:`fill_segment`).  Returns None
    when the layout does not match this label space.
    """
    count = len(keys)
    if not layout or not count:
        return None
    index_of = {key: i for i, key in enumerate(keys) if key is not None}
    positions: List[Optional[Point]] = [None] * count
    label_of = {}  # layout nucleotide index -> label index
    for q, nt in enumerate(layout.get("nucleotides", [])):
        index = index_of.get((nt["chain"], nt["num"], (nt.get("icode") or "").strip()))
        if index is not None and positions[index] is None:
            positions[index] = (float(nt["x"]), float(nt["y"]))
            label_of[q] = index
    placed = [p for p in positions if p is not None]
    if len(placed) < 2 or 2 * len(placed) < len(index_of):
        return None

    centre = (
        sum(p[0] for p in placed) / len(placed),
        sum(p[1] for p in placed) / len(placed),
    )
    occupied = _Occupied(placed)
    missing = [i for i, p in enumerate(positions) if p is None]
    segments = _segments(chain_ids, count)
    for first, last in segments:
        if not fill_segment(positions, first, last, occupied, centre):
            return None
    spread(positions, missing)

    # A connector is a backbone step drawn as an arrow; it only survives when
    # the two residues are still neighbours in this label space.
    connectors = sorted(
        [label_of[a] + 1, label_of[b] + 1]
        for a, b in layout.get("connectors", [])
        if a in label_of and b in label_of and label_of[b] == label_of[a] + 1
    )
    pixels, size = _to_pixels(positions)
    return {
        "svg_paths": viewer_export.build_svg_paths(pixels),
        "dimensions": size,
        "connectors": connectors,
        # 1-based labels after which the backbone stops (chain ends).
        "backbone_breaks": [last + 1 for _, last in segments[:-1]],
        "_layout": {
            "id": LAYOUT3D_ID,
            "placed": len(placed),
            "filled": count - len(placed),
            "metrics": layout.get("metrics", {}),
            # The view of the 3D structure this layout is closest to.
            "view": layout.get("view"),
        },
    }
