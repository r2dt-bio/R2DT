"""Plane and space geometry shared by every stage of the layout.

Rotations, the 45/90 degree angle grid, circular arcs and Bezier curves used
to route single strands, and segment-crossing tests (brute force for small
inputs, a uniform grid index for large drawings).
"""

from __future__ import annotations

import math

import numpy as np

# ConvexHull and QhullError live in a C extension pylint cannot inspect
from scipy.spatial import (  # pylint: disable=no-name-in-module
    ConvexHull,
    QhullError,
    cKDTree,
)

CURVE_SAMPLES = 80  # points per sampled arc or Bezier curve


def rot(angle: float) -> np.ndarray:
    """2x2 matrix of the counter-clockwise rotation by ``angle`` radians."""
    return np.array(
        [[math.cos(angle), -math.sin(angle)], [math.sin(angle), math.cos(angle)]]
    )


def snap(angle: float) -> float:
    """Nearest multiple of 90 deg, or of 45 deg when clearly diagonal."""
    best, cost = 0.0, 1e9
    for q in range(8):
        grid = q * math.pi / 4
        off = abs(((angle - grid + math.pi) % (2 * math.pi)) - math.pi)
        penalty = off + (math.radians(12) if q % 2 else 0)
        if penalty < cost:
            best, cost = grid, penalty
    return best


def upright(angle: float) -> float:
    """Nearest multiple of 90 deg."""
    return round(angle / (math.pi / 2)) * (math.pi / 2)


def unit(vec: np.ndarray) -> np.ndarray:
    """``vec`` scaled to length 1 (a zero vector stays zero)."""
    norm = float(np.linalg.norm(vec))
    return vec / norm if norm > 1e-9 else vec * 0.0


def kabsch(src: np.ndarray, dst: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rotation ``rmat`` and translation ``t`` minimising ``|rmat src + t - dst|``."""
    src_c, dst_c = src.mean(0), dst.mean(0)
    cov = (src - src_c).T @ (dst - dst_c)
    left, _, right_t = np.linalg.svd(cov)
    det_sign = np.sign(np.linalg.det(right_t.T @ left.T))
    rmat = right_t.T @ np.diag([1, 1, det_sign]) @ left.T
    return rmat, dst_c - rmat @ src_c


def signed_angle(rmat: np.ndarray, axis: np.ndarray) -> float:
    """Angle in [0, 2 pi) by which ``rmat`` turns vectors about ``axis``."""
    ref = np.cross(axis, [1, 0, 0] if abs(axis[0]) < 0.9 else [0, 1, 0])
    ref /= np.linalg.norm(ref)
    turned = rmat @ ref
    turned -= axis * (turned @ axis)
    return math.atan2(np.cross(ref, turned) @ axis, ref @ turned) % (2 * math.pi)


def arc_curve(start, end, length, side, samples=CURVE_SAMPLES) -> np.ndarray:
    """Circular arc from ``start`` to ``end`` of the given length.

    The arc bulges to ``side`` (+1: left of start -> end); a length no longer
    than the chord gives the straight segment.
    """
    chord = float(np.linalg.norm(end - start))
    frac = np.linspace(0.0, 1.0, samples)[:, None]
    if length <= chord * 1.001 or chord < 1e-9:
        return start + (end - start) * frac
    lo, hi = 1e-6, math.pi - 1e-6  # half-angle x: sin(x)/x = chord/length
    for _ in range(60):
        half = (lo + hi) / 2
        if math.sin(half) / half > chord / length:
            lo = half
        else:
            hi = half
    half = (lo + hi) / 2
    radius = length / (2 * half)
    along = (end - start) / chord
    normal = side * np.array([-along[1], along[0]])
    centre = (start + end) / 2 - normal * radius * math.cos(half)
    a0 = math.atan2(*(start - centre)[::-1])
    apex = centre + normal * radius
    turn = math.atan2(*(apex - centre)[::-1]) - a0
    turn = (turn + math.pi) % (2 * math.pi) - math.pi
    sweep = 2 * half if turn >= 0 else -2 * half
    ang = a0 + sweep * frac[:, 0]
    return centre + radius * np.stack([np.cos(ang), np.sin(ang)], 1)


def bezier(start, end, t_start, t_end, handle) -> np.ndarray:
    """Cubic Bezier leaving ``start`` along ``t_start`` and entering ``end`` along ``t_end``."""
    s = np.linspace(0.0, 1.0, CURVE_SAMPLES)[:, None]
    p1, p2 = start + t_start * handle, end - t_end * handle
    return (
        (1 - s) ** 3 * start
        + 3 * (1 - s) ** 2 * s * p1
        + 3 * (1 - s) * s**2 * p2
        + s**3 * end
    )


def along_curve(curve: np.ndarray, count: int) -> tuple[np.ndarray, float]:
    """``count`` points at equal arc length strictly inside the curve, and its length."""
    seg = np.linalg.norm(np.diff(curve, axis=0), axis=1)
    cum = np.concatenate([[0.0], np.cumsum(seg)])
    at = cum[-1] * np.arange(1, count + 1) / (count + 1)
    pts = np.stack(
        [np.interp(at, cum, curve[:, 0]), np.interp(at, cum, curve[:, 1])], 1
    )
    return pts, float(cum[-1])


def _cross2(u, v):
    return u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]


def cross_mask(p1, r1, p2, r2) -> np.ndarray:
    """Proper crossings between segment arrays ``p + t r``; shared endpoints excluded."""
    denom = _cross2(r1, r2)
    qp = p2 - p1
    with np.errstate(divide="ignore", invalid="ignore"):
        t = _cross2(qp, r2) / denom
        v = _cross2(qp, r1) / denom
    return (
        (np.abs(denom) > 1e-9)
        & (t > 1e-3)
        & (t < 1 - 1e-3)
        & (v > 1e-3)
        & (v < 1 - 1e-3)
    )


def _owned(owner, who) -> bool:
    if owner is None:
        return False
    if isinstance(owner, (set, frozenset, tuple)):
        return who in owner
    return owner == who


class SegmentIndex:
    """Uniform grid over segments, for crossing queries on large drawings."""

    def __init__(self, segs=(), cell=2.0, owners=None):
        self.cell = cell
        self.grid: dict = {}
        self.p: list = []
        self.r: list = []
        self.owner: list = []
        for q, (a, b) in enumerate(segs):
            self.add(a, b, owners[q] if owners is not None else None)

    def _cells(self, a, b):
        a, b = np.asarray(a, float), np.asarray(b, float)
        n = max(1, int(np.linalg.norm(b - a) / (self.cell / 3)) + 1)
        pts = a + (b - a) * np.linspace(0, 1, n + 1)[:, None]
        return {(int(x), int(y)) for x, y in np.floor(pts / self.cell)}

    def add(self, a, b, owner=None) -> int:
        """Index the segment a-b; returns its number."""
        i = len(self.p)
        self.p.append(np.asarray(a, float))
        self.r.append(np.asarray(b, float) - np.asarray(a, float))
        self.owner.append(owner)
        for cell in self._cells(a, b):
            self.grid.setdefault(cell, []).append(i)
        return i

    def near(self, a, b) -> set:
        """Numbers of the indexed segments in the grid cells around a-b."""
        out = set()
        for cx, cy in self._cells(a, b):
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    out.update(self.grid.get((cx + dx, cy + dy), ()))
        return out

    def crossings(self, cand, skip_owner=None) -> int:
        """How many (candidate, indexed) segment pairs cross."""
        total = 0
        if not self.p:
            return total
        starts, steps = np.array(self.p), np.array(self.r)
        for a, b in cand:
            ids = [
                i
                for i in self.near(a, b)
                if skip_owner is None or not _owned(self.owner[i], skip_owner)
            ]
            if not ids:
                continue
            ids = np.array(ids)
            a_ = np.asarray(a, float)
            hit = cross_mask(
                a_[None], (np.asarray(b, float) - a_)[None], starts[ids], steps[ids]
            )
            total += int(hit.sum())
        return total

    def pairs(self) -> list[tuple[int, int]]:
        """All crossing pairs (i < j) among the indexed segments.

        Segments are rasterised by samples cell/3 apart, so two segments that
        cross may occupy only neighbouring cells, never a common one; pairs
        are therefore collected over each cell and its eight neighbours.
        """
        cand = set()
        for (cx, cy), ids in self.grid.items():
            around = [
                s
                for dx in (-1, 0, 1)
                for dy in (-1, 0, 1)
                for s in self.grid.get((cx + dx, cy + dy), ())
            ]
            cand.update((a, b) for a in ids for b in around if a < b)
        if not cand:
            return []
        c = np.array(sorted(cand))
        starts, steps = np.array(self.p), np.array(self.r)
        hit = cross_mask(
            starts[c[:, 0]], steps[c[:, 0]], starts[c[:, 1]], steps[c[:, 1]]
        )
        return [tuple(x) for x in c[hit]]


def crossings_between(cand, segs) -> int:
    """How many segments in ``cand`` cross a segment in ``segs`` (shared endpoints excluded)."""
    if not cand:
        return 0
    if isinstance(segs, SegmentIndex):
        return segs.crossings(cand)
    if not segs:
        return 0
    if len(segs) > 400:
        return SegmentIndex(segs).crossings(cand)
    c = np.asarray(cand, float)
    s = np.asarray(segs, float)
    hit = cross_mask(
        c[:, 0][:, None],
        (c[:, 1] - c[:, 0])[:, None],
        s[:, 0][None],
        (s[:, 1] - s[:, 0])[None],
    )
    return int(hit.sum())


def count_crossings(segs) -> int:
    """Number of crossing pairs among ``segs``."""
    if len(segs) < 2:
        return 0
    return len(SegmentIndex(segs).pairs())


def self_crossings(poly) -> int:
    """Number of places where the polyline ``poly`` crosses itself."""
    segs = list(zip(poly[:-1], poly[1:]))
    return crossings_between(segs, segs) // 2


def hull_edges(points: np.ndarray) -> list:
    """Edges of the convex hull of a ladder (its outline for crossing tests)."""
    if len(points) < 3:
        return [(points[0], points[-1])] if len(points) == 2 else []
    try:
        hull = ConvexHull(points)
    except QhullError:  # collinear points
        order = np.argsort(points @ (points[-1] - points[0]))
        return [(points[order[0]], points[order[-1]])]
    return [(points[i], points[j]) for i, j in hull.simplices]


def near_body_pairs(pts: list, gap: float) -> list[tuple[int, int]]:
    """Pairs of point clouds whose bounding circles come within ``gap``."""
    if len(pts) < 2:
        return []
    cen = np.array([p.mean(0) for p in pts])
    rad = np.array(
        [
            float(np.max(np.linalg.norm(p - c, axis=1))) if len(p) else 0.0
            for p, c in zip(pts, cen)
        ]
    )
    pairs = cKDTree(cen).query_pairs(float(2 * rad.max() + gap))
    return [
        (a, b)
        for a, b in pairs
        if np.linalg.norm(cen[a] - cen[b]) <= rad[a] + rad[b] + gap
    ]
