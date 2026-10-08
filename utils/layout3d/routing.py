"""First placement of the single strands.

A run between two ladders is routed as a circular arc (arcs cannot cross
themselves) or a smooth Bezier exit along the helix, whichever clashes least
with what is already drawn.  A run whose anchors are too far apart to span
becomes a connector: its two halves hang off the anchors, joined by one
elastic step drawn as an arrow.  A chain end hangs off its last ladder.
"""

from __future__ import annotations

import math

import numpy as np

from utils.layout3d.constants import D_MIN, SEP_LADDER, STRETCH
from utils.layout3d.drawing import Drawing
from utils.layout3d.geometry import (
    SegmentIndex,
    along_curve,
    arc_curve,
    bezier,
    crossings_between,
    rot,
    self_crossings,
    unit,
)

HANG_TURNS = (0, 30, -30, 60, -60, 90, -90, 120, -120, 150, -150, 180)


def _or_zero(v):
    return v if v is not None else 0


class Router:
    """Routes runs against the points (``occupied``) and segments (``segs``) drawn so far."""

    def __init__(self, dr: Drawing, occupied: np.ndarray, segs):
        self.dr, self.occupied, self.segs = dr, occupied, segs

    def hang(self, anchor, count, direction, toward=None) -> np.ndarray:
        """``count`` nucleotides leaving ``anchor``, curling gently, in the freest direction."""
        p0 = self.dr.xy(anchor)
        best_key, best_pts = (math.inf, math.inf), None
        for turn in HANG_TURNS:
            for curl in (0.0, 0.25, -0.25):
                d = rot(math.radians(turn)) @ direction
                pts, p, ang = [], p0.copy(), 0.0
                for _ in range(count):
                    p = p + rot(ang) @ d
                    pts.append(p.copy())
                    ang += curl
                pts = np.array(pts).reshape(-1, 2)
                clash = 0.0
                if len(self.occupied) and count:
                    dd = np.linalg.norm(pts[:, None] - self.occupied[None], axis=2).min(
                        1
                    )
                    clash = float(np.sum(np.clip(SEP_LADDER * 1.1 - dd, 0, None)))
                poly = np.vstack([p0, pts]) if count else p0[None]
                crossing = 0
                if count:
                    crossing = crossings_between(
                        list(zip(poly[:-1], poly[1:])), self.segs
                    )
                reach = 0.0
                if toward is not None and count:
                    reach = 0.02 * float(np.linalg.norm(pts[-1] - toward))
                key = (crossing, clash + reach + 0.01 * abs(turn) / 30)
                if key < best_key:
                    best_key, best_pts = key, pts
        return best_pts

    def connector(self, a, run, b):
        """Hang the two halves of a run off its anchors, joined by one elastic step.

        Returns (points, elastic step).
        """
        m = len(run)
        pa, pb = self.dr.xy(a), self.dr.xy(b)
        ala, sda = self.dr.exit_dir(a, leaving=True)
        alb, sdb = self.dr.exit_dir(b, leaving=False)
        if ala is not None or sda is not None:
            ta = unit(sum(v for v in (ala, sda) if v is not None))
        else:
            ta = unit(pb - pa)
        if alb is not None or sdb is not None:
            tb = unit(
                sum(
                    v
                    for v in (alb, (-sdb if sdb is not None else None))
                    if v is not None
                )
            )
        else:
            tb = unit(pb - pa)
        h1 = (m + 1) // 2
        first = self.hang(a, h1, unit(ta + 0.3 * unit(pb - pa)), toward=pb)
        rest = Router(
            self.dr,
            np.vstack([self.occupied, first]) if len(first) else self.occupied,
            self.segs,
        )
        second = rest.hang(b, m - h1, unit(-tb + 0.3 * unit(pa - pb)), toward=pa)[::-1]
        pts = np.vstack([first, second]) if m else np.zeros((0, 2))
        left = run[h1 - 1] if h1 > 0 else a
        right = run[h1] if h1 < m else b
        return pts, (left, right)

    def _shapes(self, a, b, count):
        """Candidate curves between anchors a and b, with a bias (lower is preferred)."""
        pa, pb = self.dr.xy(a), self.dr.xy(b)
        ala, sda = self.dr.exit_dir(a, leaving=True)
        alb, sdb = self.dr.exit_dir(b, leaving=False)
        length = float(count + 1)
        prefer = None
        if ala is not None or sda is not None:
            prefer = unit(_or_zero(ala) + _or_zero(sda))
        d = unit(pb - pa)
        left = np.array([-d[1], d[0]])
        shapes = []
        for side in (1, -1):  # circular arcs cannot cross themselves
            bias = 0.0 if prefer is None or (prefer @ left) * side >= 0 else 0.5
            shapes.append((arc_curve(pa, pb, length, side), bias))
        for variant in range(2):  # smooth exits along the helix, when they stay simple
            sa, sb = _or_zero(sda), _or_zero(sdb)
            if variant == 1:
                sa, sb = -sa, -sb
            ta = unit(_or_zero(ala) + sa)
            tb = unit(_or_zero(alb) - sb)
            if not np.any(ta) or not np.any(tb):
                continue
            lo, hi = 0.2, 0.6 * length + 1.0
            curve = None
            for _ in range(30):
                h = (lo + hi) / 2
                curve = bezier(pa, pb, ta, tb, h)
                if (
                    float(np.sum(np.linalg.norm(np.diff(curve, axis=0), axis=1)))
                    < length
                ):
                    lo = h
                else:
                    hi = h
            shapes.append((curve, 0.25 + 0.5 * variant))
        return shapes

    def between(self, a, run, b):
        """Points for a run between two ladders, and its elastic step (or None)."""
        m = len(run)
        pa, pb = self.dr.xy(a), self.dr.xy(b)
        chord = float(np.linalg.norm(pb - pa))
        if chord > STRETCH * (m + 1):
            return self.connector(a, run, b)
        if m == 0:
            return np.zeros((0, 2)), None
        length = float(m + 1)
        best_key, best_pts = (math.inf, math.inf), None
        for curve, bias in self._shapes(a, b, m):
            pts, drawn = along_curve(curve, m)
            poly = np.vstack([pa, pts, pb])
            if self_crossings(poly) or self_crossings(curve[::4]):
                continue
            clash = 0.0
            if len(self.occupied):
                dd = np.linalg.norm(pts[:, None] - self.occupied[None], axis=2).min(1)
                clash = float(np.sum(np.clip(D_MIN * 1.2 - dd, 0, None)))
            crossing = crossings_between(list(zip(poly[:-1], poly[1:])), self.segs)
            key = (crossing, clash + bias + abs(drawn - length) * 0.5)
            if key < best_key:
                best_key, best_pts = key, pts
        if (
            best_pts is None or best_key[0] > 0
        ):  # every route tangles: make it a connector
            return self.connector(a, run, b)
        return best_pts, None

    def route_one(self, a, run, b):
        """Points for one run (anchored at a and/or b), and its elastic step (or None)."""
        if a is not None and b is not None:
            return self.between(a, run, b)
        m = len(run)
        anchor, sign = (a, 1) if a is not None else (b, -1)
        if anchor is None:  # a chain without helices
            return np.array([[q * 1.0, -5.0] for q in range(m)]), None
        al, sd = self.dr.exit_dir(anchor, leaving=sign == 1)
        t = unit(_or_zero(al) * sign + _or_zero(sd) * 0.6)
        if not np.any(t):
            t = np.array([0.0, -1.0 * sign])
        pts = self.hang(anchor, m, t)
        if sign == -1:
            pts = pts[::-1]
        return np.array(pts), None


def make_connector(dr: Drawing, a, run, b):
    """Turn a run into a connector against everything drawn except the run itself."""
    router = Router(
        dr, dr.occupied_now(exclude=set(run)), SegmentIndex(dr.drawn_segments())
    )
    return router.connector(a, run, b)


def route(dr: Drawing, only=None) -> None:
    """Route every single-stranded run (or those starting in ``only``), shortest first."""
    router = Router(dr, dr.occupied_now(), SegmentIndex(dr.drawn_segments()))
    for nt, p in dr.free.items():  # runs kept from an earlier pass
        nx = dr.mol.next[nt]
        if nx is not None and dr.placed(nx) and (nt, nx) not in dr.elastic:
            router.segs.add(p, dr.xy(nx))
    todo = []
    for a, run, b in dr.runs():
        if dr.symmap is not None and dr.nt_rep(run[0])[1] != 0:
            continue  # copies follow their representative
        if only is not None and run[0] not in only:
            continue
        todo.append((a, run, b))
    todo.sort(key=lambda r: len(r[1]))
    for a, run, b in todo:
        pts, elastic_at = router.route_one(a, run, b)
        for nt, p in zip(run, pts):
            dr.free[nt] = p
        if elastic_at is not None:
            dr.elastic.add(elastic_at)
        chain = (
            ([dr.xy(a)] if a is not None else [])
            + list(pts)
            + ([dr.xy(b)] if b is not None else [])
        )
        nts = ([a] if a is not None else []) + run + ([b] if b is not None else [])
        for q in range(len(chain) - 1):
            if (nts[q], nts[q + 1]) not in dr.elastic:
                router.segs.add(chain[q], chain[q + 1])
        if len(pts):
            router.occupied = np.vstack([router.occupied, pts])
    dr.copy_free()
