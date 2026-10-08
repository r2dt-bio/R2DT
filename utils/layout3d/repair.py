"""Route, relax and repair single strands until the spacing rules hold.

A run left stretched or tangled after relaxation becomes a connector; if
nothing is left to repair but nucleotides still touch, the drawing is
enlarged around the crowded spots.  A final guarantee pass separates any
touching ladders and moves any still-crowded single-stranded nucleotide to
the nearest free spot, so no two nucleotides overlap in any drawing.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.spatial import cKDTree

from utils.layout3d.constants import D_MIN, SPACING_FLOOR
from utils.layout3d.drawing import Drawing, obstacle_points
from utils.layout3d.geometry import near_body_pairs, rot
from utils.layout3d.model import Model
from utils.layout3d.relax import relax
from utils.layout3d.routing import make_connector, route
from utils.layout3d.symmetry import SymMap, Symmetry


def separate_bodies(dr: Drawing, need=D_MIN, iters=400) -> None:
    """Push apart any two ladders whose nucleotides are closer than ``need``."""
    stacks = dr.stacks
    if len(stacks) < 2:
        return
    local = [
        np.array([rot(k.theta) @ np.array(v, float) for v in k.local.values()])
        for k in stacks
    ]
    for _ in range(iters):
        pts = [loc + k.pos for loc, k in zip(local, stacks)]
        move = np.zeros((len(stacks), 2))
        worst = 0.0
        for a, b in near_body_pairs(pts, need):
            d = pts[a][:, None] - pts[b][None]
            dist = np.linalg.norm(d, axis=2)
            closest = np.unravel_index(np.argmin(dist), dist.shape)
            if dist[closest] < need:
                worst = max(worst, need - dist[closest])
                u = d[closest] / max(dist[closest], 1e-6)
                move[a] += u * (need - dist[closest] + 0.02) / 2
                move[b] -= u * (need - dist[closest] + 0.02) / 2
        if worst < 1e-3:
            break
        if dr.symmap is not None:
            folded = np.zeros_like(move)
            for bi, (rep, q) in enumerate(dr.stack_rep):
                folded[rep] += dr.symmap.vec(-q, move[bi])
            for bi, (rep, q) in enumerate(dr.stack_rep):
                move[bi] = dr.symmap.vec(q, folded[rep]) if q else folded[rep]
        for bi, k in enumerate(stacks):
            k.pos = k.pos + move[bi]


class _SpotFinder:
    """Free spots for a crowded free nucleotide and all its symmetry copies."""

    def __init__(self, dr: Drawing, need: float):
        self.dr, self.need = dr, need

    def _fits(self, cand: np.ndarray, members, others: cKDTree) -> np.ndarray:
        dr, need = self.dr, self.need
        ok = np.ones(len(cand), bool)
        for _, q in members:  # every symmetry copy must land in free space too
            if q == 0 or dr.symmap is None:
                images = cand
            else:
                images = np.array([dr.symmap.pt(q, c) for c in cand])
            dd, _ = others.query(images)
            ok &= dd >= need
        if (
            len(members) > 1 and dr.symmap is not None
        ):  # copies must not meet each other
            for x, (_, q1) in enumerate(members):
                for _, q2 in members[x + 1 :]:
                    c1 = np.array([dr.symmap.pt(q1, c) for c in cand])
                    c2 = np.array([dr.symmap.pt(q2, c) for c in cand])
                    ok &= np.linalg.norm(c1 - c2, axis=1) >= need
        return ok

    def find(self, p0: np.ndarray, members, others: cKDTree, near: list):
        """Nearest ring spot round p0 that fits, closest to the backbone neighbours."""
        for r in np.arange(0.25, 12.0, 0.25):
            n = max(8, int(2 * math.pi * r / 0.35))
            ang = np.linspace(0, 2 * math.pi, n, endpoint=False)
            cand = p0 + r * np.stack([np.cos(ang), np.sin(ang)], 1)
            idx = np.where(self._fits(cand, members, others))[0]
            if len(idx):
                score = [sum(np.linalg.norm(cand[i] - b) for b in near) for i in idx]
                return cand[idx[int(np.argmin(score))]]
        return None


def _snapshot(dr: Drawing):
    """(positions, their nucleotide ids, points: those positions then obstacle points)."""
    pos = dr.all_xy()
    obst = []
    for k in dr.stacks:
        rmat = rot(k.theta)
        obst += [rmat @ o + k.pos for o in obstacle_points(dr.stems, k)]
    ids = list(pos)
    pts = np.array([pos[i] for i in ids])
    return pos, ids, np.vstack([pts] + ([np.array(obst)] if obst else []))


def _crowded(dr: Drawing, ids: list, allp: np.ndarray, radius: float) -> set:
    """Representatives of free nucleotides with anything else within ``radius``."""
    tree = cKDTree(allp)
    crowded = set()
    for q, nt in enumerate(ids):
        if nt not in dr.free:
            continue
        if [j for j in tree.query_ball_point(allp[q], radius) if j != q]:
            crowded.add(dr.nt_rep(nt)[0])
    return crowded


def legalise(dr: Drawing, need=D_MIN, verbose=False) -> int:
    """Move every free nucleotide that is still crowded to the nearest free spot.

    This is the guarantee behind "no two nucleotides overlap": whatever the
    relaxation left, a crowded single-stranded nucleotide is relocated (its
    steps may become connectors), so the drawing is overlap-free by construction.
    Returns the number of nucleotides moved.
    """
    moved = 0
    finder = _SpotFinder(dr, need)
    separate_bodies(dr, need)
    # copies of every representative (for symmetric drawings a spot must suit them all)
    orbit = {}
    for r in dr.mol.res:
        if r.idx in dr.free:
            rep, q = dr.nt_rep(r.idx)
            orbit.setdefault(rep, []).append((r.idx, q))
    for _ in range(4):
        pos, ids, allp = _snapshot(dr)
        index = {nt: q for q, nt in enumerate(ids)}
        crowded = _crowded(dr, ids, allp, need * SPACING_FLOOR)
        if not crowded:
            break
        for rep in crowded:
            members = orbit.get(rep, [(rep, 0)])
            keep = np.ones(len(allp), bool)
            keep[[index[m] for m, _ in members if m in index]] = False
            near = [
                pos[x]
                for x in (dr.mol.prev[rep], dr.mol.next[rep])
                if x is not None and x in pos
            ]
            best = finder.find(dr.free[rep], members, cKDTree(allp[keep]), near)
            if best is None:
                continue
            for m, q in members:
                p = best if q == 0 or dr.symmap is None else dr.symmap.pt(q, best)
                dr.free[m] = p
                if m in index:
                    allp[index[m]] = p
            moved += 1
    if verbose and moved:
        print(f"      legalised {moved} crowded nucleotides")
    return moved


def draw_loops(
    model: Model, sym: Symmetry | None, symmap: SymMap | None, verbose=False
) -> Drawing:
    """Route, relax, and repair until the spacing rules hold; returns the drawing.

    A run left stretched or tangled after relaxation becomes a connector (its
    halves hang off the anchors, one elastic step drawn as an arrow); if nothing
    is left to repair but nucleotides still touch, the drawing is enlarged.
    """
    dr = Drawing(model, sym, symmap)
    route(dr)
    expansions = 0
    for attempt in range(8):
        relax(dr, verbose=verbose, springs=True, iters=1500)
        relax(dr, verbose=verbose, springs=False, iters=1500)
        dmin, _ = dr.check()
        bad = dr.trouble()
        if symmap is not None:
            bad = [r for r in bad if dr.nt_rep(r[1][0])[1] == 0]
        if verbose:
            print(
                f"      attempt {attempt + 1}: min spacing {dmin:.2f}, "
                f"{len(bad)} stretched/tangled runs"
            )
        if dmin >= SPACING_FLOOR * D_MIN and not bad:
            legalise(dr, verbose=verbose)
            return dr
        if bad:
            for a, run, b in bad:
                pts, el = make_connector(dr, a, run, b)
                for nt, p in zip(run, pts):
                    dr.free[nt] = p
                dr.elastic.add(el)
            dr.copy_free()
        if dmin < SPACING_FLOOR * D_MIN and expansions < 3:
            # make room where it is needed: ladders move apart around crowded strands
            dr.expand_around(dr.crowded_points(), amount=1.0)
            expansions += 1
    relax(dr, verbose=verbose, springs=False, iters=3000)
    legalise(dr, verbose=verbose)
    return dr
