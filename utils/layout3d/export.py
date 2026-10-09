"""Machine-readable outputs: layout JSON and a letter-free thumbnail SVG."""

from __future__ import annotations

import json

import numpy as np

from utils.layout3d.model import Model
from utils.layout3d.render import stack_colours


def _hex(colour) -> str:
    return "#" + "".join(f"{int(255 * v):02x}" for v in colour)


def write_thumbnail(model: Model, pos: dict, arrows: list, out) -> None:
    """Letter-free SVG for small previews: backbone, coloured rungs, connectors."""
    mol = model.mol
    pts = np.array(list(pos.values()))
    lo, hi = pts.min(0) - 1.5, pts.max(0) + 1.5
    w, h = hi - lo

    def svg_xy(p):  # SVG y points down
        return p[0] - lo[0], hi[1] - p[1]

    colour = stack_colours(model)
    stroke = max(0.35, 0.012 * max(w, h))
    arrow_set = set(arrows)
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="100%" height="100%" '
        f'viewBox="0 0 {w:.2f} {h:.2f}" preserveAspectRatio="xMidYMid meet">',
        '<g stroke-linecap="round" stroke-linejoin="round" fill="none">',
    ]
    for r in mol.res:
        nx = mol.next[r.idx]
        if nx is None or r.idx not in pos or nx not in pos:
            continue
        (x1, y1), (x2, y2) = svg_xy(pos[r.idx]), svg_xy(pos[nx])
        line = f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
        if (r.idx, nx) in arrow_set:
            parts.append(
                line + f'stroke="#9a9a9a" stroke-width="{stroke * 0.6:.2f}" '
                f'stroke-dasharray="{stroke * 2:.2f} {stroke * 1.5:.2f}"/>'
            )
        else:
            parts.append(line + f'stroke="#8a8a8a" stroke-width="{stroke:.2f}"/>')
    for k in model.stacks:
        c = _hex(colour[k.kid])
        for sid, _ in k.items:
            for i, j in model.stems[sid].bps:
                if i in pos and j in pos:
                    (x1, y1), (x2, y2) = svg_xy(pos[i]), svg_xy(pos[j])
                    parts.append(
                        f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                        f'stroke="{c}" stroke-width="{stroke * 1.6:.2f}"/>'
                    )
    parts.append("</g></svg>")
    with open(out, "w") as handle:
        handle.write("\n".join(parts))


def layout_dict(
    model: Model, pos: dict, arrows: list, metrics: dict, view=None
) -> dict:
    """Nucleotide coordinates (drawing units, y up), connectors, helices and metrics.

    ``view`` is the one view of the 3D structure the drawing is closest to:
    the unit vectors, in the coordinates of the structure, drawn as +x
    (``right``) and +y (``up``).  None when no single view fits the drawing.
    """
    mol = model.mol
    placed = [r for r in mol.res if r.idx in pos]
    index = {r.idx: q for q, r in enumerate(placed)}
    return {
        "nucleotides": [
            {
                "chain": r.chain,
                "num": r.num,
                "icode": r.icode,
                "name": r.name,
                "one": r.one,
                "x": round(float(pos[r.idx][0]), 3),
                "y": round(float(pos[r.idx][1]), 3),
            }
            for r in placed
        ],
        "connectors": [
            [index[a], index[b]] for a, b in arrows if a in index and b in index
        ],
        "helices": [
            {
                "name": model.stems[sid].name,
                "stack": k.kid,
                "pairs": [
                    [index[i], index[j]]
                    for i, j in model.stems[sid].bps
                    if i in index and j in index
                ],
            }
            for k in model.stacks
            for sid, _ in k.items
        ],
        "metrics": metrics,
        "view": (
            None
            if view is None
            else {
                "right": [round(float(v), 5) for v in view[0]],
                "up": [round(float(v), 5) for v in view[1]],
            }
        ),
    }


def write_layout_json(layout: dict, out) -> None:
    """Write a :func:`layout_dict` as JSON."""
    with open(out, "w") as handle:
        json.dump(layout, handle)
