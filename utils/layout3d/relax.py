"""Relaxation of the whole drawing: single strands move freely, ladders as rigid bodies.

Every iteration accumulates position corrections from five terms and applies
their average:

1. spacing -- nucleotides at least D_MIN apart (hard) plus legibility
   clearances between strands and ladders (soft, yielding first);
2. backbone -- every step at most D_MIN long (or its run's fair share of a
   longer chord); elastic connector steps only resist compression.  Steps
   move single strands only: a ladder is never dragged by its backbone;
3. no hairpin-tight kinks in single strands;
4. internal loops and multiloops inflate towards circles of their perimeter;
5. (optionally) a weak pull between tertiary partners.

Ladders move with the mean push on their points.  For symmetric drawings the
corrections of all copies are averaged onto the representatives.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree

from utils.layout3d.constants import (
    D_MIN,
    PAIR_WIDTH,
    SEP_BODIES,
    SEP_LADDER,
    SEP_STRANDS,
    STRETCH,
)
from utils.layout3d.drawing import Drawing, nested_loops, obstacle_points
from utils.layout3d.geometry import rot


def _rigid_points(dr: Drawing):
    """(stack index, offset from the stack position, nt or -1) of every rigid point."""
    rb, roff, rnt = [], [], []
    for bi, k in enumerate(dr.stacks):
        rmat = rot(k.theta)
        for nt, loc in k.local.items():
            rb.append(bi)
            roff.append(rmat @ np.array(loc, float))
            rnt.append(nt)
        for o in obstacle_points(dr.stems, k):
            rb.append(bi)
            roff.append(rmat @ o)
            rnt.append(-1)
    return (
        np.array(rb, int),
        np.array(roff, float).reshape(-1, 2),
        np.array(rnt, int),
    )


class _System:  # pylint: disable=too-many-instance-attributes
    """Index arrays of the relaxation: points, links, triples, balloons, springs."""

    def __init__(self, dr: Drawing):
        self.dr = dr
        self.rb, self.roff, self.rnt = _rigid_points(dr)
        self.free_ids = sorted(dr.free)
        self.nr, self.nf = len(self.rb), len(self.free_ids)
        self.np_ = self.nr + self.nf
        self.point = {int(nt): q for q, nt in enumerate(self.rnt) if nt >= 0}
        for q, nt in enumerate(self.free_ids):
            self.point[nt] = self.nr + q
        self.body_of = np.concatenate([self.rb, -np.ones(self.nf, int)])
        self.invm = np.concatenate([np.full(self.nr, 0.25), np.ones(self.nf)])
        self.is_obst = np.concatenate([self.rnt < 0, np.zeros(self.nf, bool)])
        self.run_of = self._run_of()
        self.links = self._links()
        self.allowance = self._allowance()
        self.tri = self._triples()
        self.balloons = self._balloons()
        self.springs = self._springs()

    def _run_of(self):
        """For free points: the index of the run they belong to."""
        run_of = -np.ones(self.nr + self.nf, int)
        for ri, (_, run, _) in enumerate(self.dr.runs()):
            for nt in run:
                if nt in self.point and self.point[nt] >= self.nr:
                    run_of[self.point[nt]] = ri
        return run_of

    def _links(self):
        """(la, lb, elastic, bonded): backbone links not inside one ladder, and all step keys."""
        mol, point = self.dr.mol, self.point
        la, lb, lel, bonded = [], [], [], []
        for r in mol.res:
            nx = mol.next[r.idx]
            if nx is None or r.idx not in point or nx not in point:
                continue
            pa, pb = point[r.idx], point[nx]
            bonded.append(min(pa, pb) * self.np_ + max(pa, pb))
            if self.body_of[pa] >= 0 and self.body_of[pa] == self.body_of[pb]:
                continue
            la.append(pa)
            lb.append(pb)
            lel.append((r.idx, nx) in self.dr.elastic)
        return (
            np.array(la, int),
            np.array(lb, int),
            np.array(lel, bool),
            np.array(sorted(set(bonded)), dtype=np.int64),
        )

    def _allowance(self):
        """Per link: the anchors and steps of its run (a step may stretch to chord / steps)."""
        dr, point = self.dr, self.point
        la, lb = self.links[0], self.links[1]
        run_a = np.full(len(la), -1)
        run_b = np.full(len(la), -1)
        steps = np.ones(len(la))
        run_anchor = {}
        for a_, run, b_ in dr.runs():
            if a_ is not None and b_ is not None and a_ in point and b_ in point:
                if any(step in dr.elastic for step in zip([a_] + run, run + [b_])):
                    continue  # a connector's halves stay compact
                for nt in [a_] + run:
                    run_anchor[nt] = (point[a_], point[b_], len(run) + 1)
        for q, (pa, _) in enumerate(zip(la, lb)):
            nt = int(self.rnt[pa]) if pa < self.nr else self.free_ids[pa - self.nr]
            if nt in run_anchor:
                run_a[q], run_b[q], steps[q] = run_anchor[nt]
        return run_a, run_b, steps, run_a >= 0

    def _triples(self):
        """(prev, next) points around every free nucleotide, for the anti-kink term."""
        mol, point, elastic = self.dr.mol, self.point, self.dr.elastic
        tri = []
        for nt in self.free_ids:
            p, n = mol.prev[nt], mol.next[nt]
            if p is not None and n is not None and p in point and n in point:
                if (p, nt) not in elastic and (nt, n) not in elastic:
                    tri.append((point[p], point[n]))
        return np.array(tri, int).reshape(-1, 2)

    def _balloons(self):
        """(points, target radius) of every loop that inflates."""
        dr, point = self.dr, self.point
        balloons = []
        for members, helices in nested_loops(dr.mol, dr.stems, dr.stacks, dr.body):
            idx = [point[x] for x in members if x in point]
            if len(idx) >= 4:
                perimeter = len(idx) * D_MIN + helices * (PAIR_WIDTH - D_MIN)
                balloons.append((np.array(idx, int), perimeter / (2 * math.pi)))
        return balloons

    def _springs(self):
        """Point pairs of tertiary partners involving a single strand."""
        dr, mol, point = self.dr, self.dr.mol, self.point
        spr = []
        for i, j, _ in mol.pairs:
            if i in point and j in point and (i in dr.free or j in dr.free):
                if dr.partner.get(i) == j and i in dr.body:
                    continue
                if mol.seq_gap(i, j) is not None and mol.seq_gap(i, j) < 2:
                    continue
                spr.append((point[i], point[j]))
        return np.array(spr, int).reshape(-1, 2)


class _Symmetry:
    """Representatives and orbit sizes of stacks and free points."""

    def __init__(self, dr: Drawing, free_ids: list[int]):
        self.dr = dr
        nf = len(free_ids)
        self.frep = np.arange(nf)
        self.fq = np.zeros(nf, int)
        if dr.symmap is not None:
            fidx = {nt: q for q, nt in enumerate(free_ids)}
            for q_, nt in enumerate(free_ids):
                rep, q = dr.nt_rep(nt)
                if q != 0 and rep in fidx:
                    self.frep[q_], self.fq[q_] = fidx[rep], q
        self.is_rep_body = np.array(
            [rep == bi for bi, (rep, _) in enumerate(dr.stack_rep)]
        )
        self.body_orbit = np.ones(len(dr.stacks))
        for rep, q in dr.stack_rep:
            if q != 0:
                self.body_orbit[rep] += 1
        self.free_orbit = np.ones(nf)
        for q_ in np.where(self.fq != 0)[0]:
            self.free_orbit[self.frep[q_]] += 1

    def expand(self, pos: np.ndarray, free: np.ndarray) -> None:
        """Place every copy by the symmetry image of its representative (in place)."""
        dr = self.dr
        if dr.symmap is None:
            return
        for bi, (rep, q) in enumerate(dr.stack_rep):
            if q != 0:
                pos[bi] = dr.symmap.pt(q, pos[rep])
        for q_ in np.where(self.fq != 0)[0]:
            free[q_] = dr.symmap.pt(self.fq[q_], free[self.frep[q_]])

    def fold(self, d_pos: np.ndarray, d_free: np.ndarray) -> None:
        """Average the copies' corrections onto their representatives (in place)."""
        dr = self.dr
        if dr.symmap is None:
            return
        for bi, (rep, q) in enumerate(dr.stack_rep):
            if q != 0:
                d_pos[rep] += dr.symmap.vec(-q, d_pos[bi])
        for q_ in np.where(self.fq != 0)[0]:
            d_free[self.frep[q_]] += dr.symmap.vec(-self.fq[q_], d_free[q_])
        d_pos /= self.body_orbit[:, None]
        d_free /= self.free_orbit[:, None]
        d_pos[~self.is_rep_body] = 0
        d_free[self.fq != 0] = 0


class _Step:
    """Force accumulation for one iteration."""

    def __init__(self, x: np.ndarray):
        self.x = x
        self.delta = np.zeros_like(x)
        self.cnt = np.zeros(len(x))

    def spacing(self, sys_: _System, it: int) -> float:
        """Push apart points that are too close; returns the worst hard overlap."""
        x, body_of = self.x, sys_.body_of
        pairs = cKDTree(x).query_pairs(
            max(SEP_STRANDS, SEP_BODIES, SEP_LADDER), output_type="ndarray"
        )
        if len(pairs) == 0:
            return 0.0
        a, b = pairs[:, 0], pairs[:, 1]
        lo_, hi_ = np.minimum(a, b), np.maximum(a, b)
        keep = ~((body_of[a] == body_of[b]) & (body_of[a] >= 0))
        keep &= ~np.isin(lo_ * sys_.np_ + hi_, sys_.links[3])
        a, b = a[keep], b[keep]
        if len(a) == 0:
            return 0.0
        fa, fb = body_of[a] < 0, body_of[b] < 0
        need = np.full(len(a), D_MIN)
        need = np.where(fa & fb & (sys_.run_of[a] != sys_.run_of[b]), SEP_STRANDS, need)
        need = np.where(
            (fa ^ fb) & ~(sys_.is_obst[a] | sys_.is_obst[b]), SEP_LADDER, need
        )
        need = np.where(
            ~fa & ~fb & ~sys_.is_obst[a] & ~sys_.is_obst[b], SEP_BODIES, need
        )
        d = x[a] - x[b]
        dist = np.linalg.norm(d, axis=1)
        close = dist < need
        a, b, d, dist, need = a[close], b[close], d[close], dist[close], need[close]
        if len(a) == 0:
            return 0.0
        zero = dist < 1e-6
        d[zero] = np.random.default_rng(it).normal(size=(int(zero.sum()), 2))
        dist = np.maximum(np.linalg.norm(d, axis=1), 1e-6)
        u = d / dist[:, None]
        hard = np.clip(D_MIN - dist, 0, None)  # overlap: must go
        soft = np.clip(
            need - np.maximum(dist, D_MIN), 0, None
        )  # legibility: yields first
        over = hard + 0.3 * soft
        worst = float(hard.max()) if len(hard) else 0.0
        wa = sys_.invm[a] / (sys_.invm[a] + sys_.invm[b])
        np.add.at(self.delta, a, (over * wa)[:, None] * u)
        np.add.at(self.delta, b, -(over * (1 - wa))[:, None] * u)
        np.add.at(self.cnt, a, 1)
        np.add.at(self.cnt, b, 1)
        return worst

    def backbone(self, sys_: _System) -> float:  # pylint: disable=too-many-locals
        """Keep steps at most one unit (or their run's share); returns the worst step error."""
        la, lb, lel, _ = sys_.links
        if len(la) == 0:
            return 0.0
        x, body_of = self.x, sys_.body_of
        run_a, run_b, steps, has_run = sys_.allowance
        d = x[lb] - x[la]
        dist = np.maximum(np.linalg.norm(d, axis=1), 1e-6)
        allow = np.ones(len(la))
        if has_run.any():
            chord = np.linalg.norm(x[run_b[has_run]] - x[run_a[has_run]], axis=1)
            allow[has_run] = np.clip(chord / steps[has_run], 1.0, STRETCH)
        goal = np.where(lel, np.maximum(dist, 0.95), np.clip(dist, 0.95, allow))
        err = dist - goal
        fa, fb = body_of[la] < 0, body_of[lb] < 0
        free_link = ~lel & (fa | fb)
        worst = float(np.abs(err[free_link]).max()) if free_link.any() else 0.0
        u = d / dist[:, None]
        # steps move single strands only: a ladder is never dragged by its backbone
        wa = np.where(fa & fb, 0.5, np.where(fa, 1.0, 0.0))
        wb = np.where(fa & fb, 0.5, np.where(fb, 1.0, 0.0))
        np.add.at(self.delta, la, (err * wa)[:, None] * u)
        np.add.at(self.delta, lb, -(err * wb)[:, None] * u)
        np.add.at(self.cnt, la, wa > 0)
        np.add.at(self.cnt, lb, wb > 0)
        # gentle tension between ladders joined by a stretched step
        rr = ~fa & ~fb & (body_of[la] != body_of[lb])
        if rr.any():
            pull = (np.clip(dist[rr] - 1.0, 0, 1.0) * 0.01)[:, None] * u[rr]
            np.add.at(self.delta, la[rr], pull)
            np.add.at(self.delta, lb[rr], -pull)
        return worst

    def kinks(self, tri: np.ndarray) -> None:
        """No hairpin-tight kinks in single strands."""
        if len(tri) == 0:
            return
        d = self.x[tri[:, 1]] - self.x[tri[:, 0]]
        dist = np.maximum(np.linalg.norm(d, axis=1), 1e-6)
        short = np.clip(1.75 - dist, 0, None) * 0.5
        u = d / dist[:, None]
        np.add.at(self.delta, tri[:, 0], -(short * 0.5)[:, None] * u)
        np.add.at(self.delta, tri[:, 1], (short * 0.5)[:, None] * u)
        np.add.at(self.cnt, tri[:, 0], short > 0)
        np.add.at(self.cnt, tri[:, 1], short > 0)

    def inflate(self, balloons: list) -> None:
        """Loops push outward until they are round."""
        for idx, radius in balloons:
            c = self.x[idx].mean(0)
            d = self.x[idx] - c
            dist = np.maximum(np.linalg.norm(d, axis=1), 1e-6)
            push = np.clip(0.92 * radius - dist, 0, None) * 0.5
            if push.any():
                np.add.at(self.delta, idx, (push / dist)[:, None] * d)
                np.add.at(self.cnt, idx, push > 0)

    def attract(self, spr: np.ndarray) -> None:
        """Weak pull between interacting nucleotides."""
        if len(spr) == 0:
            return
        d = self.x[spr[:, 1]] - self.x[spr[:, 0]]
        dist = np.maximum(np.linalg.norm(d, axis=1), 1e-6)
        pull = np.clip(dist - 3.0, 0, None) * 0.01
        u = d / dist[:, None]
        np.add.at(self.delta, spr[:, 0], pull[:, None] * u)
        np.add.at(self.delta, spr[:, 1], -pull[:, None] * u)


def relax(dr: Drawing, iters=2500, verbose=False, springs=True):
    """Relax the drawing in place; returns (worst overlap, worst step error)."""
    sys_ = _System(dr)
    sym = _Symmetry(dr, sys_.free_ids)
    rb, roff, nr = sys_.rb, sys_.roff, sys_.nr
    pos = np.array([k.pos for k in dr.stacks], float).reshape(-1, 2)
    target = pos.copy()
    free = np.array([dr.free[nt] for nt in sys_.free_ids], float).reshape(-1, 2)
    nbody = np.zeros(len(dr.stacks))
    if nr:
        nbody = np.bincount(rb, minlength=len(dr.stacks)).astype(float)
    worst = (9.0, 9.0)
    it = 0
    for it in range(iters):
        sym.expand(pos, free)
        step = _Step(np.concatenate([pos[rb] + roff, free]) if nr else free.copy())
        wc = step.spacing(sys_, it)
        wl = step.backbone(sys_)
        step.kinks(sys_.tri)
        step.inflate(sys_.balloons)
        if springs:
            step.attract(sys_.springs)
        avg = step.delta / np.maximum(step.cnt, 1)[:, None]
        # rigid bodies move with the push on their points
        d_pos = np.zeros_like(pos)
        if nr:
            np.add.at(d_pos, rb, avg[:nr])
            d_pos /= np.maximum(nbody, 1)[:, None] ** 0.35
        d_pos += 0.002 * (target - pos)
        d_free = avg[nr:]
        sym.fold(d_pos, d_free)
        pos += d_pos
        free += d_free
        worst = (wc, wl)
        if it > 50 and wc < 0.01 and wl < 0.01:
            break
    sym.expand(pos, free)
    for bi, k in enumerate(dr.stacks):
        k.pos = pos[bi].copy()
    for q, nt in enumerate(sys_.free_ids):
        dr.free[nt] = free[q].copy()
    if verbose:
        print(
            f"      relax: {it + 1} iterations, worst overlap {worst[0]:.3f}, "
            f"worst step error {worst[1]:.3f}"
        )
    return worst
