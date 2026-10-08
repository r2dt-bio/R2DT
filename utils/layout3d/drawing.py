"""Every nucleotide's position: ladders are rigid bodies, single strands are free.

Hard rules, checked at the end:

* no two nucleotide centres closer than D_MIN;
* every backbone step between free nucleotides at most one D_MIN long;
* ladder interiors and hairpin-loop interiors are filled with obstacle points.

With steps no longer than the minimum spacing, two backbone segments cannot
cross (in a convex quadrilateral the diagonals are longer than either pair of
opposite sides), so a relaxed drawing is overlap-free and its backbone is
traceable.  The only exceptions are the deliberate connectors: runs whose
anchors are too far apart to span get one elastic step, drawn as an arrow.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree

from utils.layout3d.constants import D_MIN, SPACING_FLOOR, STRETCH
from utils.layout3d.geometry import SegmentIndex, rot, unit
from utils.layout3d.helices import Stack, Stem
from utils.layout3d.model import Model
from utils.layout3d.structure import Structure
from utils.layout3d.symmetry import SymMap, Symmetry, shift_nt


def stack_pairs(stems: list[Stem], k: Stack) -> list[tuple[int, int]]:
    """Every base pair of every stem in stack k."""
    return [bp for sid, _ in k.items for bp in stems[sid].bps]


def obstacle_points(stems: list[Stem], k: Stack) -> list[np.ndarray]:
    """Ladder-frame points filling a ladder's interior and its hairpin loops."""
    loc = {nt: np.array(v, float) for nt, v in k.local.items()}
    pts = []
    ladder = [
        (loc[i], loc[j]) for i, j in stack_pairs(stems, k) if i in loc and j in loc
    ]
    if ladder:
        ts = [p[0] for pair in ladder for p in pair]
        # the axis, including the gaps between stacked stems
        for t in np.arange(min(ts), max(ts) + 1e-6, 1.0):
            pts.append(np.array([t, 0.0]))
    for sid, loop in k.loops:
        ring = np.array([loc[x] for x in loop if x in loc])
        if (
            len(ring) >= 3 and sid is None
        ):  # an internal-loop bulge: close it along the ladder
            ring = np.vstack([ring, (ring[0] + ring[-1]) / 2])
        if len(ring) < 3:
            continue
        centre = ring.mean(0)
        radius = float(np.mean(np.linalg.norm(ring - centre, axis=1)))
        pts.append(centre)
        r = radius - D_MIN
        while r > 0.45:
            n = max(3, int(math.ceil(2 * math.pi * r / D_MIN)))
            pts += [
                centre
                + r
                * np.array(
                    [math.cos(2 * math.pi * q / n), math.sin(2 * math.pi * q / n)]
                )
                for q in range(n)
            ]
            r -= D_MIN
    return pts


def _closed_loop(mol: Structure, partner: dict, i: int, j: int):
    """(members, helices) of the loop closed by pair i-j, or None when it is not nested."""
    members, helices, k = [i, j], 1, i + 1
    while k < j:
        if mol.res[k].chain != mol.res[i].chain:
            return None
        if k in partner and partner[k] > k:
            members += [k, partner[k]]
            helices += 1
            k = partner[k] + 1
        elif k in partner:
            return None
        else:
            members.append(k)
            k += 1
    return members, helices


def nested_loops(mol: Structure, stems: list[Stem], stacks: list[Stack], body: dict):
    """Internal loops and multiloops of the nested helices: (nucleotides, n_helices).

    Pseudoknotted stems are left out (longest stems win); hairpin loops are rigid
    already, and a loop whose helices all sit in one ladder cannot be inflated.
    """
    units = sorted(
        (stems[sid].bps for k in stacks for sid, _ in k.items), key=len, reverse=True
    )
    chosen = []
    for bps in units:
        crossing = any(
            i < k < j < l or k < i < l < j for i, j in chosen for k, l in bps
        )
        if not crossing:
            chosen += bps
    partner = {}
    for i, j in chosen:
        partner[i], partner[j] = j, i
    loops = []
    for i, j in chosen:
        if mol.res[i].chain != mol.res[j].chain:
            continue
        nxt = mol.next[i]
        if nxt is not None and partner.get(nxt) == mol.prev[j]:
            continue  # stacked pair inside a stem, not a loop
        found = _closed_loop(mol, partner, i, j)
        if found is None or found[1] < 2:
            continue
        members, helices = found
        if len({body.get(x) for x in members if x in body}) < 2:
            continue
        loops.append((members, helices))
    return loops


class Drawing:
    """Positions of all nucleotides: ladder nucleotides via their stack, the rest free.

    ``elastic`` holds the backbone steps allowed to stretch (the arrowed
    steps of connectors).  For symmetric drawings every stack and free
    nucleotide has a representative in tile 0 and a rotation count.
    """

    def __init__(
        self, model: Model, sym: Symmetry | None = None, symmap: SymMap | None = None
    ):
        self.model = model
        self.sym, self.symmap = sym, symmap
        self.body: dict[int, int] = {}  # nt -> stack index
        for bi, k in enumerate(model.stacks):
            for nt in k.local:
                self.body[nt] = bi
        self.free: dict[int, np.ndarray] = {}
        self.elastic: set[tuple[int, int]] = set()  # backbone steps allowed to stretch
        self.stack_rep = [
            (k.rep if k.rep is not None else bi, k.q)
            for bi, k in enumerate(model.stacks)
        ]
        if symmap is not None:
            kid_to_index = {k.kid: bi for bi, k in enumerate(model.stacks)}
            self.stack_rep = [(kid_to_index[r], q) for r, q in self.stack_rep]

    @property
    def mol(self) -> Structure:
        """The structure being drawn."""
        return self.model.mol

    @property
    def stems(self) -> list[Stem]:
        """All stems (including symmetry copies)."""
        return self.model.stems

    @property
    def stacks(self) -> list[Stack]:
        """The ladders."""
        return self.model.stacks

    @property
    def partner(self) -> dict[int, int]:
        """Pairing partner of every nucleotide in a stem."""
        return self.model.partner

    # -- positions ------------------------------------------------------------
    def xy(self, nt):
        """Drawing position of nt, or None if it is not placed yet."""
        if nt in self.body:
            k = self.stacks[self.body[nt]]
            return rot(k.theta) @ np.array(k.local[nt], float) + k.pos
        return self.free.get(nt)

    def placed(self, nt) -> bool:
        """Does nt have a position?"""
        return nt in self.body or nt in self.free

    def all_xy(self) -> dict[int, np.ndarray]:
        """Position of every placed nucleotide, in structure order."""
        return {r.idx: self.xy(r.idx) for r in self.mol.res if self.placed(r.idx)}

    def nt_rep(self, nt):
        """(representative nucleotide, rotation count) under the assembly symmetry."""
        if self.symmap is None:
            return nt, 0
        q = self.sym.tile.get(self.mol.res[nt].chain, 0)
        if q == 0:
            return nt, 0
        rep = shift_nt(self.mol, self.sym, nt, -q)
        return (rep, q) if rep is not None else (nt, 0)

    # -- runs and obstacles ---------------------------------------------------
    def runs(self):
        """(anchor before, [free nts], anchor after) for every single-stranded run."""
        out = []
        for ch in self.mol.chains:
            cur = []
            for i in (r.idx for r in self.mol.res if r.chain == ch):
                if i in self.body:
                    if cur:
                        out.append(cur)
                        cur = []
                else:
                    cur.append(i)
            if cur:
                out.append(cur)
        result = []
        for run in out:
            a, b = self.mol.prev[run[0]], self.mol.next[run[-1]]
            result.append(
                (a if a in self.body else None, run, b if b in self.body else None)
            )
        return result

    def exit_dir(self, a, leaving=True):
        """(along, side): directions in which the backbone leaves (or enters) a ladder at a."""
        mol = self.mol
        nb = mol.prev[a] if leaving else mol.next[a]
        along = None
        if nb is not None and nb in self.body and self.body[nb] == self.body[a]:
            if leaving:
                along = unit(self.xy(a) - self.xy(nb))
            else:
                along = unit(self.xy(nb) - self.xy(a))
        side = None
        p = self.partner.get(a)
        if p is not None and p in self.body and self.body[p] == self.body[a]:
            side = unit(self.xy(a) - self.xy(p))
        if along is None and side is None:
            return None, None
        return along, side

    def drawn_segments(self):
        """Segments already fixed: ladder strands, rungs, hairpin loops, steps between ladders."""
        segs = []
        mol = self.mol
        for r in mol.res:
            nx = mol.next[r.idx]
            if nx is not None and r.idx in self.body and nx in self.body:
                segs.append((self.xy(r.idx), self.xy(nx)))
        for k in self.stacks:
            for i, j in stack_pairs(self.stems, k):
                if i in self.body and j in self.body:
                    segs.append((self.xy(i), self.xy(j)))
        return segs

    def occupied_now(self, exclude=()) -> np.ndarray:
        """Nucleotides (except ``exclude``) and ladder obstacle points."""
        pts = [self.xy(nt) for nt in self.body] + [
            p for nt, p in self.free.items() if nt not in exclude
        ]
        for k in self.stacks:
            rmat = rot(k.theta)
            pts += [rmat @ o + k.pos for o in obstacle_points(self.stems, k)]
        return np.array(pts) if pts else np.zeros((0, 2))

    # -- symmetry -------------------------------------------------------------
    def sync_elastic(self):
        """Every symmetry copy of an elastic step is elastic too."""
        if self.symmap is None:
            return
        for u, v in list(self.elastic):
            for q in range(1, self.sym.n):
                uq = shift_nt(self.mol, self.sym, u, q)
                vq = shift_nt(self.mol, self.sym, v, q)
                if uq is not None and vq is not None:
                    self.elastic.add((uq, vq))

    def copy_free(self):
        """Place every free copy by the symmetry image of its representative."""
        self.sync_elastic()
        if self.symmap is None:
            return
        for r in self.mol.res:
            nt = r.idx
            if nt in self.body:
                continue
            rep, q = self.nt_rep(nt)
            if q != 0 and rep in self.free:
                self.free[nt] = self.symmap.pt(q, self.free[rep])

    # -- crowding -------------------------------------------------------------
    def crowded_points(self, need=SPACING_FLOOR * D_MIN):
        """Positions of free nucleotides that are closer than ``need`` to anything."""
        pos = self.all_xy()
        ids = list(pos)
        if len(ids) < 2:
            return np.zeros((0, 2))
        pts = np.array([pos[i] for i in ids])
        tree = cKDTree(pts)
        out = []
        for q, nt in enumerate(ids):
            if nt in self.free and len(tree.query_ball_point(pts[q], need)) > 1:
                out.append(pts[q])
        return np.array(out).reshape(-1, 2)

    def expand_around(self, spots, amount=1.5, reach=6.0):
        """Push ladders (and the strands between them) away from crowded spots only."""
        if len(spots) == 0:
            return

        def push(p):
            d = p - spots
            dist = np.maximum(np.linalg.norm(d, axis=1), 1e-6)
            w = amount * np.exp(-((dist / reach) ** 2))
            return (w[:, None] * d / dist[:, None]).sum(0) / max(1.0, len(spots) ** 0.5)

        shift = {bi: push(k.pos) for bi, k in enumerate(self.stacks)}
        if (
            self.symmap is not None
        ):  # keep the copies in step with their representatives
            for bi, (rep, q) in enumerate(self.stack_rep):
                if q != 0:
                    shift[bi] = self.symmap.vec(q, shift[rep])
        for bi, k in enumerate(self.stacks):
            k.pos = k.pos + shift[bi]
        for nt in list(self.free):
            self.free[nt] = self.free[nt] + push(self.free[nt])
        self.copy_free()

    # -- checks ---------------------------------------------------------------
    def check(self):
        """Smallest nucleotide spacing and the steps drawn as connectors (arrows)."""
        pos = self.all_xy()
        pts = np.array([pos[i] for i in pos])
        dmin = float("inf")
        if len(pts) > 1:
            dd, _ = cKDTree(pts).query(pts, k=2)
            dmin = float(dd[:, 1].min())
        arrows = []
        for r in self.mol.res:
            nx = self.mol.next[r.idx]
            if nx is None or r.idx not in pos or nx not in pos:
                continue
            both_rigid = r.idx in self.body and nx in self.body
            same_body = both_rigid and self.body[r.idx] == self.body[nx]
            limit = (
                3.6 if both_rigid else 2.2
            )  # a hop between neighbouring ladders stays a line
            stretched = np.linalg.norm(pos[nx] - pos[r.idx]) > limit
            if (r.idx, nx) in self.elastic or (not same_body and stretched):
                arrows.append((r.idx, nx))
        return dmin, arrows

    def _is_connector(self, key) -> bool:
        a, run, b = key
        steps = zip(
            ([a] if a is not None else []) + list(run),
            list(run) + ([b] if b is not None else []),
        )
        return any(step in self.elastic for step in steps)

    def trouble(self):
        """Runs that ended up stretched or tangled: (anchor, run, anchor) tuples."""
        pos = self.all_xy()
        of = {}
        for a, run, b in self.runs():
            for nt in run:
                of[nt] = (a, tuple(run), b)
        bad = set()
        steps, owners = [], []
        for r in self.mol.res:
            nx = self.mol.next[r.idx]
            if nx is None or r.idx not in pos or nx not in pos:
                continue
            if (r.idx, nx) in self.elastic:
                continue
            key = of.get(r.idx) or of.get(nx)
            d = float(np.linalg.norm(pos[nx] - pos[r.idx]))
            if key is not None and d > 1.15 and not self._is_connector(key):
                a, run, b = key
                # the anchors are too far apart to span
                if a is not None and b is not None:
                    chord = float(np.linalg.norm(pos[b] - pos[a]))
                    if chord > STRETCH * (len(run) + 1):
                        bad.add(key)
            steps.append((pos[r.idx], pos[nx]))
            owners.append(key)
        # tangles: two steps that cross, at least one in a free run
        if len(steps) > 1:
            for i, j in SegmentIndex(steps).pairs():
                cands = [c for c in (owners[i], owners[j]) if c is not None]
                if cands:
                    bad.add(max(cands, key=lambda c: len(c[1])))
        return [
            (a, list(run), b) for a, run, b in bad if a is not None and b is not None
        ]
