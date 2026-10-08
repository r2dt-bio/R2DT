"""Full static diagram (SVG/PNG) of a finished layout, drawn with matplotlib.

Ladders show Watson-Crick pairs as rungs, G-U wobbles as dots and every other
pair by its Leontis-Westhof symbol(s); tertiary pairs are thin lines with the
same symbols.  Helix names, every-10th numbers and chain ends are placed in
the freest nearby spot; connectors are arrows.
"""

from __future__ import annotations

import colorsys
import math

import matplotlib
import numpy as np
from matplotlib.figure import Figure
from matplotlib.patches import Circle, FancyArrowPatch, RegularPolygon

from utils.layout3d.constants import PAIR_WIDTH
from utils.layout3d.drawing import obstacle_points
from utils.layout3d.geometry import rot, unit
from utils.layout3d.model import Model

WATSON_CRICK = {"AU", "UA", "GC", "CG"}
WOBBLE = {"GU", "UG"}
PX_PER_UNIT = 22  # pixels per drawing unit
GLYPH = 0.42  # size of a Leontis-Westhof symbol, in drawing units
# Reproducible SVG: fixed ids, no creation date.
SVG_RC = {"svg.fonttype": "none", "svg.hashsalt": "layout3d"}


def palette(n: int) -> list[tuple[float, float, float]]:
    """n well-separated colours (golden-ratio hue steps)."""
    cols = []
    for q in range(n):
        h = (q * 0.61803398875) % 1.0
        cols.append(colorsys.hls_to_rgb(h, 0.45, 0.65))
    return cols


def stack_colours(model: Model) -> dict[int, tuple]:
    """Colour of every stack: 5'-to-3' palette order, grey for symmetric assemblies."""
    stems, stacks = model.stems, model.stacks
    if model.sym:
        return {k.kid: (0.25, 0.25, 0.25) for k in stacks}
    pal = palette(len(stacks))
    order = sorted(stacks, key=lambda k: min(stems[s].bps[0][0] for s, _ in k.items))
    return {k.kid: pal[q] for q, k in enumerate(order)}


def oriented_lw(lw_of: dict, i: int, j: int) -> str:
    """Leontis-Westhof class of pair (i, j), edges in the order i, j.

    ``lw_of`` is keyed by (low, high) nucleotide index; the edge letters are
    swapped when i > j.  Pairs missing from ``lw_of`` are cWW.
    """
    key = (min(i, j), max(i, j))
    lw = lw_of.get(key, "cWW")
    if key != (i, j) and len(lw) == 3:
        lw = lw[0] + lw[2] + lw[1]
    return lw


def lw_symbols(start, end, lw: str, size: float) -> list[tuple]:
    """Leontis-Westhof symbol(s) between two nucleotides: [(centre, edge, angle, cis)].

    Circle = Watson-Crick edge, square = Hoogsteen, triangle = sugar edge;
    filled for cis, open for trans.  When the two edges differ, each symbol
    sits on its own nucleotide's side and ``angle`` points at that nucleotide
    (a triangle points at its nucleotide).
    """
    if len(lw) != 3 or lw[0].lower() not in "ct":
        return []
    cis = lw[0].lower() == "c"
    e1, e2 = lw[1].upper(), lw[2].upper()
    d = end - start
    length = float(np.linalg.norm(d))
    if length < 1e-6:
        return []
    u = d / length
    mid = (start + end) / 2
    if e1 == e2:
        places = [(mid, e1, u)]
    else:
        places = [(mid - u * size * 0.6, e1, -u), (mid + u * size * 0.6, e2, u)]
    return [(c, e, math.atan2(toward[1], toward[0]), cis) for c, e, toward in places]


def _glyph_patches(symbols, color, size, z):
    for c, e, ang, cis in symbols:
        fc = color if cis else "white"
        style = {"fc": fc, "ec": color, "lw": 0.8, "zorder": z}
        if e == "W":
            yield Circle(c, size * 0.5, **style)
        elif e == "H":
            yield RegularPolygon(
                c, 4, radius=size * 0.62, orientation=ang + math.pi / 4, **style
            )
        else:
            yield RegularPolygon(
                c, 3, radius=size * 0.62, orientation=ang - math.pi / 2, **style
            )


def free_spot(candidates, blockers, want):
    """First candidate at least ``want`` from every blocker, else the roomiest: (spot, room)."""
    best, best_d = candidates[0], -1.0
    for c in candidates:
        d = (
            float(np.min(np.linalg.norm(blockers - c, axis=1)))
            if len(blockers)
            else 9.0
        )
        if d >= want:
            return c, d
        if d > best_d:
            best, best_d = c, d
    return best, best_d


class _Renderer:  # pylint: disable=too-many-instance-attributes
    """Draws one layout onto a matplotlib axes; labels avoid everything drawn."""

    def __init__(self, model: Model, pos: dict, arrows: list):
        self.model, self.pos, self.arrows = model, pos, arrows
        pts = np.array(list(pos.values()))
        self.lo, self.hi = pts.min(0) - 4, pts.max(0) + 4
        size = (
            (self.hi[0] - self.lo[0]) * PX_PER_UNIT / 100,
            (self.hi[1] - self.lo[1] + 2) * PX_PER_UNIT / 100,
        )
        self.fig = Figure(figsize=size, dpi=100)
        self.ax = self.fig.add_axes([0, 0, 1, 1])
        self.ax.set_xlim(self.lo[0], self.hi[0])
        self.ax.set_ylim(self.lo[1], self.hi[1] + 2)
        self.ax.set_aspect("equal")
        self.ax.axis("off")
        self.fs = 0.62 * PX_PER_UNIT * 72 / 100
        self.in_helix = {}
        for k in model.stacks:
            for sid, _ in k.items:
                for i, j in model.stems[sid].bps:
                    self.in_helix[i] = self.in_helix[j] = k
        self.stack_col = stack_colours(model)
        self.chain_col = dict(zip(model.mol.chains, palette(len(model.mol.chains))))
        self.blockers = self._blockers()
        self.labels = []

    def colour_of(self, nt):
        """Letter colour: by chain for assemblies, else by stack (grey when unpaired)."""
        if self.model.sym:
            return self.chain_col[self.model.mol.res[nt].chain]
        if nt in self.in_helix:
            return self.stack_col[self.in_helix[nt].kid]
        return (0.3, 0.3, 0.3)

    def _blockers(self) -> np.ndarray:
        """Places labels must avoid: nucleotides, backbone, ladder and loop interiors, arrows."""
        mol, pos = self.model.mol, self.pos
        blockers = [pos[i] for i in pos]
        for r in mol.res:
            nx = mol.next[r.idx]
            if nx is not None and r.idx in pos and nx in pos:
                blockers.append((pos[r.idx] + pos[nx]) / 2)
        for k in self.model.stacks:
            rmat = rot(k.theta)
            blockers += [rmat @ o + k.pos for o in obstacle_points(self.model.stems, k)]
        for a, b in self.arrows:  # connectors are drawn as gentle arcs
            pa, pb = pos[a], pos[b]
            mid = (pa + pb) / 2 + 0.15 * np.array([-(pb - pa)[1], (pb - pa)[0]])
            for f in np.linspace(0.1, 0.9, max(3, int(np.linalg.norm(pb - pa)))):
                blockers.append((1 - f) ** 2 * pa + 2 * (1 - f) * f * mid + f**2 * pb)
        return np.array(blockers)

    def _taken(self) -> np.ndarray:
        return np.vstack(
            [self.blockers] + ([np.array(self.labels)] if self.labels else [])
        )

    def backbone(self):
        """Plain steps (dotted where the chain is broken), and connectors as arrows."""
        mol, pos = self.model.mol, self.pos
        arrow_set = set(self.arrows)
        for r in mol.res:
            nx = mol.next[r.idx]
            if nx is None or r.idx not in pos or nx not in pos:
                continue
            pa, pb = pos[r.idx], pos[nx]
            if (r.idx, nx) in arrow_set:
                self.ax.add_patch(
                    FancyArrowPatch(
                        pa,
                        pb,
                        arrowstyle="-|>",
                        mutation_scale=9,
                        lw=0.9,
                        color=(0.35, 0.35, 0.35),
                        connectionstyle="arc3,rad=0.15",
                        shrinkA=6,
                        shrinkB=7,
                        zorder=1,
                    )
                )
                continue
            self.ax.plot(
                [pa[0], pb[0]],
                [pa[1], pb[1]],
                "-" if mol.bonded[r.idx] else ":",
                color=(0.55, 0.55, 0.55),
                lw=1.0,
                zorder=1,
                solid_capstyle="round",
            )

    def rungs(self):
        """Helix rungs: Watson-Crick lines, G-U dots, anything else by its LW symbol."""
        mol, pos = self.model.mol, self.pos
        lw_of = {(i, j): lw for i, j, lw in mol.pairs}
        for k in self.model.stacks:
            col = self.stack_col[k.kid]
            for sid, _ in k.items:
                for i, j in self.model.stems[sid].bps:
                    if i not in pos or j not in pos:
                        continue
                    pa, pb = pos[i], pos[j]
                    d = pb - pa
                    length = np.linalg.norm(d)
                    if length < 1e-6:
                        continue
                    lw = oriented_lw(lw_of, i, j)
                    pair = mol.res[i].one + mol.res[j].one
                    if lw == "cWW" and pair in WATSON_CRICK:
                        s0, s1 = pa + d * 0.3 / length, pb - d * 0.3 / length
                        self.ax.plot(
                            [s0[0], s1[0]],
                            [s0[1], s1[1]],
                            "-",
                            color=col,
                            lw=1.2,
                            zorder=2,
                        )
                    elif lw == "cWW" and pair in WOBBLE:
                        self.ax.plot(*((pa + pb) / 2), "o", ms=2.6, color=col, zorder=2)
                    else:
                        for patch in _glyph_patches(
                            lw_symbols(pa, pb, lw, GLYPH), col, GLYPH, 2.5
                        ):
                            self.ax.add_patch(patch)

    def tertiary(self):
        """Pairs outside the ladders: thin line plus the Leontis-Westhof symbol."""
        mol, pos, partner = self.model.mol, self.pos, self.model.partner
        for i, j, lw in mol.pairs:
            if i not in pos or j not in pos:
                continue
            same_ladder = self.in_helix.get(j) is self.in_helix.get(i)
            if partner.get(i) == j and i in self.in_helix and same_ladder:
                continue
            gap = mol.seq_gap(i, j)
            if gap is not None and gap < 1:
                continue
            pa, pb = pos[i], pos[j]
            d = pb - pa
            length = float(np.linalg.norm(d))
            if length < 1e-6:
                continue
            canon = lw == "cWW" and mol.res[i].one + mol.res[j].one in WATSON_CRICK
            col = (0.85, 0.25, 0.2) if canon else (0.25, 0.42, 0.8)
            s0, s1 = pa + d * 0.32 / length, pb - d * 0.32 / length
            self.ax.plot(
                [s0[0], s1[0]],
                [s0[1], s1[1]],
                "-",
                color=col,
                lw=0.6,
                alpha=0.75,
                zorder=1.5,
            )
            if not canon:
                size = GLYPH * 0.85
                for patch in _glyph_patches(
                    lw_symbols(pa, pb, lw, size), col, size, 2.4
                ):
                    self.ax.add_patch(patch)

    def letters(self):
        """One letter per nucleotide on a white disc."""
        for nt, p in self.pos.items():
            self.ax.text(
                p[0],
                p[1],
                self.model.mol.res[nt].one,
                ha="center",
                va="center",
                fontsize=self.fs,
                color=self.colour_of(nt),
                fontweight="bold",
                zorder=3,
                bbox={"boxstyle": "circle,pad=0.08", "fc": "white", "ec": "none"},
            )

    def helix_labels(self):
        """Helix names beside their ladders, never inside them."""
        pos = self.pos
        for st in self.model.stems:
            if len(st.bps) < 2 or not st.name or st.bps[0][0] not in self.in_helix:
                continue
            k = self.in_helix[st.bps[0][0]]
            pts = np.array([pos[x] for bp in st.bps for x in bp if x in pos])
            c = pts.mean(0)
            v = rot(k.theta) @ np.array([1.0, 0.0])
            w = rot(k.theta) @ np.array([0.0, 1.0])
            half = 0.5 * max(1.0, float(np.ptp(pts @ v)))
            cands = []
            for off in (
                PAIR_WIDTH / 2 + 1.35,
                PAIR_WIDTH / 2 + 2.1,
                PAIR_WIDTH / 2 + 2.9,
            ):
                cands += [c + w * off, c - w * off]
            for off in (half + 1.2, half + 2.0):
                cands += [c + v * off, c - v * off]
            spot, _ = free_spot(cands, self._taken(), 1.1)
            self.labels.append(spot)
            self.ax.text(
                spot[0],
                spot[1],
                st.name,
                ha="center",
                va="center",
                fontsize=self.fs * 0.95,
                color=self.stack_col[k.kid],
                fontstyle="italic",
                fontweight="bold",
                zorder=4,
            )

    def mark(self, nt, text, size, prefer=None):
        """A number or chain-end label next to nt, with a tick when it sits further out."""
        mol, pos, partner = self.model.mol, self.pos, self.model.partner
        p = pos[nt]
        nb = [
            pos[x] for x in (mol.prev[nt], mol.next[nt]) if x is not None and x in pos
        ]
        if len(nb) >= 2:
            tang = nb[-1] - nb[0]
        else:
            tang = p - nb[0] if nb else np.array([1.0, 0.0])
        nrm = unit(np.array([-tang[1], tang[0]]))
        if nt in partner and partner[nt] in pos and (pos[partner[nt]] - p) @ nrm > 0:
            nrm = -nrm
        dirs = [nrm, -nrm] if prefer is None else [prefer, nrm, -nrm]
        dirs += [rot(q * math.pi / 6) @ nrm for q in range(1, 12)]
        cands = [p + unit(dvec) * dist for dist in (1.35, 1.8, 2.3) for dvec in dirs]
        spot, _ = free_spot(cands, self._taken(), 0.95)
        self.labels.append(spot)
        tick0, tick1 = p + unit(spot - p) * 0.42, spot - unit(spot - p) * 0.45
        if np.linalg.norm(spot - p) > 1.0:
            self.ax.plot(
                [tick0[0], tick1[0]],
                [tick0[1], tick1[1]],
                "-",
                color=(0.6, 0.6, 0.6),
                lw=0.5,
                zorder=1,
            )
        self.ax.text(
            spot[0],
            spot[1],
            text,
            ha="center",
            va="center",
            fontsize=size,
            color=(0.35, 0.35, 0.35),
            zorder=4,
        )

    def numbering(self):
        """Every 10th residue number, then the 5' and 3' ends of every chain."""
        mol, pos = self.model.mol, self.pos
        for r in mol.res:
            if r.idx in pos and r.num % 10 == 0:
                self.mark(r.idx, str(r.num), self.fs * 0.72)
        for ch in mol.chains:
            idxs = [r.idx for r in mol.res if r.chain == ch and r.idx in pos]
            if idxs:
                first, last = idxs[0], idxs[-1]
                away5 = (
                    unit(pos[first] - pos[mol.next[first]])
                    if mol.next[first] in pos
                    else None
                )
                away3 = (
                    unit(pos[last] - pos[mol.prev[last]])
                    if mol.prev[last] in pos
                    else None
                )
                self.mark(first, "5′", self.fs * 0.85, away5)
                self.mark(last, "3′", self.fs * 0.85, away3)

    def title(self, text: str):
        """Title in the top-left corner."""
        self.ax.text(
            self.lo[0] + 0.5,
            self.hi[1] + 1.5,
            text,
            ha="left",
            va="top",
            fontsize=self.fs * 1.4,
            color="black",
        )

    def save(self, out: str):
        """Write the figure (a .png also gets an .svg next to it)."""
        with matplotlib.rc_context(SVG_RC):
            outputs = [out] + ([out[:-4] + ".svg"] if out.endswith(".png") else [])
            for path in outputs:
                meta = {"Date": None} if path.endswith(".svg") else None
                self.fig.savefig(path, dpi=100, metadata=meta)


def render(model: Model, pos: dict, arrows: list, out: str, title: str) -> None:
    """Draw the finished layout to ``out`` (.svg, or .png plus .svg)."""
    renderer = _Renderer(model, pos, arrows)
    renderer.backbone()
    renderer.rungs()
    renderer.tertiary()
    renderer.letters()
    renderer.helix_labels()
    renderer.numbering()
    renderer.title(title)
    renderer.save(out)
