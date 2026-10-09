"""Numbers that judge a layout.

Readability: minimum nucleotide spacing, connectors (arrows) and crossings
between backbone steps and rungs.

Faithfulness to 3D, per drawn helix (a stem of >= 2 bp inside a ladder):

* the reference is one orthographic projection of the 3D structure: the view
  direction, 2D rotation (or reflection), scale and shift that best explain
  the drawn helix centres and helix directions together (``ViewFit``);
* ``position_error`` -- relative RMS residual of the drawn helix centres
  against the projected 3D centres: 0 is an exact projection, 1 no better
  than a single point;
* ``angle_error`` -- mean angle (degrees) between each drawn helix axis and
  its projected 3D axis, weighted by length and by how much of the axis
  lies in the plane (axes pointing at the viewer do not count);
* ``neighbours_kept`` -- fraction of each helix's nearest 3D neighbours
  (up to 3) that are also among its nearest drawn neighbours;
* ``coaxial_in_line`` -- fraction of the 3D coaxial stacks (``coaxial_3d``)
  drawn in line.  3D coaxial stacks are pairs of helix ends joined by a
  column of stacked bases (at most three junction nucleotides between the
  terminal pairs) whose axes are within 45 degrees of collinear; each end
  stacks on at most one other end;
* ``coaxial_joined`` -- how many of them are joined in one ladder.  Unlike
  the others this depends on the 3D structure and the stack detection only,
  not on where the relaxation happened to put things, so it is exactly
  reproducible across machines.

Metrics that need more helices than a layout has are None.  A tiled ring of
protomers is judged on one protomer (see ``scored_stacks``).  Layouts of some
structures are chaotic: tiny numerical differences change the discrete
choices of the relaxation, and with them the layout-level metrics.  Compare
those over a set of structures (see ``evaluate``), not one by one.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.spatial import cKDTree

from utils.layout3d.geometry import count_crossings, unit
from utils.layout3d.helices import Stem, stacking_graph, stacking_path
from utils.layout3d.model import Model

TRUTH_MAX_ANGLE = 45.0  # degrees between the axes of 3D coaxial stacks
TRUTH_MAX_PATH = 4  # stacking contacts from one terminal pair to the other
TRUTH_REACH = 30.0  # angstrom between terminal-pair centres a column can span
IN_LINE_ANGLE = 20.0  # degrees: a drawn stack is "in line" within this ...
IN_LINE_OFFSET = 1.0  # ... and with this lateral offset (drawing units)


def drawn_crossings(model: Model, pos: dict, arrows: list) -> int:
    """Crossings between backbone steps (connectors excluded) and helix rungs."""
    mol = model.mol
    segs = []
    arrow_set = set(arrows)
    for r in mol.res:
        nx = mol.next[r.idx]
        if (
            nx is not None
            and r.idx in pos
            and nx in pos
            and (r.idx, nx) not in arrow_set
        ):
            segs.append((pos[r.idx], pos[nx]))
    for k in model.stacks:
        for sid, _ in k.items:
            for i, j in model.stems[sid].bps:
                if i in pos and j in pos:
                    segs.append((pos[i], pos[j]))
    return count_crossings(segs)


def scored_stacks(model: Model) -> list:
    """The ladders the metrics judge: all of them, or tile 0 of a tiled ring.

    A tiled ring draws each protomer in its own best view and arranges the
    tiles by a 2D rotation, so no single projection can match the whole
    drawing; its faithfulness is that of one protomer.
    """
    if any(getattr(k, "q", 0) for k in model.stacks):
        return [k for k in model.stacks if getattr(k, "q", 0) == 0]
    return list(model.stacks)


class HelixFrames:
    """3D and drawn centre and axis of every drawn helix."""

    def __init__(self, model: Model, pos: dict):
        self.stems: list[Stem] = []
        c3, u3, c2, u2, w = [], [], [], [], []
        for k in scored_stacks(model):
            for sid, _ in k.items:
                st = model.stems[sid]
                mids = [
                    (pos[i] + pos[j]) / 2 for i, j in st.bps if i in pos and j in pos
                ]
                if len(st.bps) < 2 or len(mids) < 2:
                    continue
                self.stems.append(st)
                c3.append(st.c.mean(0))
                u3.append(st.u)
                c2.append(np.mean(mids, 0))
                u2.append(unit(mids[-1] - mids[0]))
                w.append(float(len(st.bps)))
        self.c3 = np.array(c3).reshape(-1, 3)
        self.u3 = np.array(u3).reshape(-1, 3)
        self.c2 = np.array(c2).reshape(-1, 2)
        self.u2 = np.array(u2).reshape(-1, 2)
        self.w = np.array(w)

    def end(self, h: int, which: int):
        """(i, j, drawn outward direction) of end ``which`` of helix h (0 first pair, 1 last)."""
        st, d = self.stems[h], self.u2[h]
        i, j = st.bps[-1] if which else st.bps[0]
        return i, j, (d if which else -d)


def _view_bases(dirs: np.ndarray) -> np.ndarray:
    """(n, 2, 3) orthonormal in-plane bases for unit view directions (n, 3)."""
    ref = np.where(np.abs(dirs[:, :1]) < 0.9, [[1.0, 0, 0]], [[0, 1.0, 0]])
    e1 = np.cross(dirs, ref)
    e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(dirs, e1)
    return np.stack([e1, e2], 1)


def _hemisphere(n: int) -> np.ndarray:
    """n roughly uniform unit vectors with z >= 0 (Fibonacci lattice)."""
    q = np.arange(n) + 0.5
    z = q / n
    r = np.sqrt(1 - z**2)
    phi = q * math.pi * (3 - math.sqrt(5))
    return np.stack([r * np.cos(phi), r * np.sin(phi), z], 1)


def _turn(theta, mirror: bool) -> np.ndarray:
    """(..., 2, 2) rotation by theta for row vectors (p @ R), then optionally mirrored."""
    c, s = np.cos(theta), np.sin(theta)
    rot2 = np.stack([np.stack([c, s], -1), np.stack([-s, c], -1)], -2)
    return rot2 @ np.diag([-1.0, 1.0]) if mirror else rot2


TURN_STEPS = 720  # coarse grid of 2D rotations, refined afterwards


class ViewFit:
    """The one view that best explains drawn helix positions and directions.

    For a view direction (with in-plane basis), drawn centres y are fitted by
    s p R + t (p: projected 3D centres; R: rotation or reflection; s >= 0) and
    drawn axis directions by the projected 3D axes turned by the same R.  The
    objective adds the two fits, each 1 for a perfect fit: the fraction of
    the centres' spread explained, and the mean cosine between directions.
    View directions are searched over a hemisphere (reflections cover the
    other side) and refined; R is scanned on a grid and refined.
    """

    def __init__(self, frames: "HelixFrames"):
        self.w = np.asarray(frames.w, float) / np.sum(frames.w)
        self.x3 = frames.c3 - self.w @ frames.c3
        self.y = frames.c2 - self.w @ frames.c2
        self.u3, self.u2 = frames.u3, frames.u2
        self.yy = float(np.einsum("ni,n,ni->", self.y, self.w, self.y))
        grid = np.arange(TURN_STEPS) * 2 * math.pi / TURN_STEPS
        self.turns = np.concatenate([_turn(grid, False), _turn(grid, True)])

    def moments(self, bases: np.ndarray):
        """Per view: cross-moments of centres (V, 2, 2) and directions (V, 2, 2), norms."""
        p = np.einsum("nk,vik->vni", self.x3, bases)
        d = np.einsum("nk,vik->vni", self.u3, bases)
        m = np.linalg.norm(d, axis=2)
        dhat = d / np.maximum(m, 1e-12)[..., None]
        wm = self.w * m
        h_pos = np.einsum("vni,n,nj->vij", p, self.w, self.y)
        h_dir = np.einsum("vni,vn,nj->vij", dhat, wm, self.u2)
        pp = np.einsum("vni,n,vni->v", p, self.w, p)
        return h_pos, h_dir, pp, wm.sum(1)

    def fits(self, moments, turns: np.ndarray):
        """(V, T) position fit and direction fit, and (V, T) optimal scales."""
        h_pos, h_dir, pp, total_dir = moments
        tr_pos = np.einsum("tij,vij->vt", turns, h_pos)
        tr_dir = np.einsum("tij,vij->vt", turns, h_dir)
        pos_ok = pp[:, None] > 1e-12
        safe_pp = np.where(pos_ok, pp[:, None], 1.0)
        pos = np.where(
            pos_ok, np.clip(tr_pos, 0, None) ** 2 / (safe_pp * max(self.yy, 1e-12)), 0.0
        )
        dir_ok = total_dir[:, None] > 1e-12
        direc = np.where(
            dir_ok, tr_dir / np.where(dir_ok, total_dir[:, None], 1.0), 0.0
        )
        scale = np.where(pos_ok, np.clip(tr_pos, 0, None) / safe_pp, 0.0)
        return pos, direc, scale

    def cost(self, bases: np.ndarray) -> np.ndarray:
        """(V,) best combined misfit per view: 2 - position fit - direction fit."""
        pos, direc, _ = self.fits(self.moments(bases), self.turns)
        return 2 - (pos + direc).max(1)

    def solve(self):
        """(position error, basis (2, 3), R (2, 2), scale) at the best view."""
        dirs = _hemisphere(2000)
        start = dirs[int(np.argmin(self.cost(_view_bases(dirs))))]

        def cost(angles):
            return float(self.cost(_view_bases(_direction(angles)[None]))[0])

        theta0 = math.acos(max(-1.0, min(1.0, start[2])))
        best = minimize(
            cost,
            [theta0, math.atan2(start[1], start[0])],
            method="Nelder-Mead",
            options={"xatol": 1e-4},
        )
        basis = _view_bases(_direction(best.x)[None])
        moments = self.moments(basis)
        pos, direc, _ = self.fits(moments, self.turns)
        t = int(np.argmax(pos + direc, axis=1)[0])
        mirror = t >= TURN_STEPS
        step = 2 * math.pi / TURN_STEPS
        theta = (t % TURN_STEPS) * step

        def misfit(angle):
            fit_p, fit_d, _ = self.fits(moments, _turn(np.array([angle]), mirror))
            return float(2 - fit_p[0, 0] - fit_d[0, 0])

        angle = minimize_scalar(
            misfit, bounds=(theta - step, theta + step), method="bounded"
        ).x
        rmat = _turn(np.array([angle]), mirror)
        fit_p, _, scale = self.fits(moments, rmat)
        error = (
            math.sqrt(max(0.0, 1.0 - float(fit_p[0, 0]))) if self.yy > 1e-12 else 0.0
        )
        return error, basis[0], rmat[0], float(scale[0, 0])


def _direction(angles) -> np.ndarray:
    return np.array(
        [
            math.sin(angles[0]) * math.cos(angles[1]),
            math.sin(angles[0]) * math.sin(angles[1]),
            math.cos(angles[0]),
        ]
    )


def fit_view(frames: "HelixFrames"):
    """Best view for the drawn helices: (position error, basis, R, scale)."""
    return ViewFit(frames).solve()


def angle_error(
    frames: "HelixFrames", basis: np.ndarray, rmat: np.ndarray
) -> float | None:
    """Weighted mean angle (deg) between drawn and projected 3D helix axes."""
    proj = frames.u3 @ basis.T  # in-plane part of each 3D axis
    inplane = np.linalg.norm(proj, axis=1)
    keep = inplane >= 0.3
    if not keep.any():
        return None
    mapped = proj[keep] @ rmat
    mapped /= np.linalg.norm(mapped, axis=1)[:, None]
    cos = np.clip(np.sum(mapped * frames.u2[keep], axis=1), -1.0, 1.0)
    weight = frames.w[keep] * inplane[keep]
    return float(np.degrees(np.arccos(cos)) @ weight / weight.sum())


def neighbours_kept(frames: HelixFrames) -> float | None:
    """Mean fraction of each helix's k nearest 3D neighbours kept among its 2D ones."""
    n = len(frames.w)
    if n < 3:
        return None
    k = min(3, n - 1)
    d3 = np.linalg.norm(frames.c3[:, None] - frames.c3[None], axis=2)
    d2 = np.linalg.norm(frames.c2[:, None] - frames.c2[None], axis=2)
    np.fill_diagonal(d3, np.inf)
    np.fill_diagonal(d2, np.inf)
    nn3 = np.argsort(d3, axis=1, kind="stable")[:, :k]
    nn2 = np.argsort(d2, axis=1, kind="stable")[:, :k]
    kept = [len(set(a) & set(b)) / k for a, b in zip(nn3, nn2)]
    return float(np.mean(kept))


def coaxial_truth(model: Model, frames: HelixFrames, stackings=None) -> list[tuple]:
    """3D coaxial stacks among the drawn helices: [((helix, end), (helix, end))].

    Ends joined by a stacking column (see module docstring) with axes within
    TRUTH_MAX_ANGLE of collinear; every end is matched at most once, shortest
    column and best alignment first.
    """
    stackings = model.mol.stackings if stackings is None else stackings
    graph = stacking_graph(stackings)
    helix_nts = {x for st in frames.stems for bp in st.bps for x in bp}
    ends = [(h, e) for h in range(len(frames.stems)) for e in (0, 1)]
    if len(ends) < 4:
        return []
    centres = np.array([frames.stems[h].c[-1 if e else 0] for h, e in ends])
    cands = []
    for a, b in sorted(cKDTree(centres).query_pairs(TRUTH_REACH)):
        (ha, ea), (hb, eb) = ends[a], ends[b]
        if hb == ha:
            continue
        sa, sb = frames.stems[ha], frames.stems[hb]
        oa = sa.u if ea else -sa.u
        ob = sb.u if eb else -sb.u
        cos = float(-(oa @ ob))
        if cos < math.cos(math.radians(TRUTH_MAX_ANGLE)):
            continue
        pa = sa.bps[-1] if ea else sa.bps[0]
        pb = sb.bps[-1] if eb else sb.bps[0]
        path = stacking_path(graph, pa, pb, helix_nts, TRUTH_MAX_PATH)
        if path is not None:
            cands.append((path, -cos, (ha, ea), (hb, eb)))
    cands.sort()
    used, truth = set(), []
    for _, _, end_a, end_b in cands:
        if end_a in used or end_b in used:
            continue
        used |= {end_a, end_b}
        truth.append((end_a, end_b))
    return truth


def drawn_in_line(frames: HelixFrames, pos: dict, end_a: tuple, end_b: tuple) -> bool:
    """Are the two helix ends drawn collinear, facing each other?"""
    ia, ja, da = frames.end(*end_a)
    ib, jb, db = frames.end(*end_b)
    pa, pb = (pos[ia] + pos[ja]) / 2, (pos[ib] + pos[jb]) / 2
    if float(da @ -db) < math.cos(math.radians(IN_LINE_ANGLE)):
        return False
    gap = pb - pa
    if float(gap @ da) <= 0:
        return False
    lateral = float(np.linalg.norm(gap - (gap @ da) * da))
    return lateral <= IN_LINE_OFFSET


def stack_links(model: Model) -> set[frozenset]:
    """Helix ends joined in one ladder: {frozenset({(sid, end), (sid, end)})}."""
    links = set()
    for k in scored_stacks(model):
        for (s1, o1), (s2, o2) in zip(k.items, k.items[1:]):
            links.add(frozenset({(s1, 1 if o1 > 0 else 0), (s2, 0 if o2 > 0 else 1)}))
    return links


def view_axes(basis: np.ndarray, rmat: np.ndarray) -> np.ndarray:
    """(2, 3) unit vectors: the 3D directions a fitted view draws as +x and +y."""
    return (basis.T @ rmat).T


def faithfulness(
    model: Model, pos: dict, stackings=None
) -> tuple[dict, np.ndarray | None]:
    """The four 3D-faithfulness metrics (see module docstring) and the fitted view.

    The view is that of :func:`view_axes`, or None with fewer than three helices.
    """
    frames = HelixFrames(model, pos)
    view = None
    out = {
        "position_error": None,
        "angle_error": None,
        "neighbours_kept": neighbours_kept(frames),
        "coaxial_3d": 0,
        "coaxial_in_line": None,
        "coaxial_joined": 0,
    }
    if len(frames.w) >= 3:
        rel, basis, rmat, _ = fit_view(frames)
        out["position_error"] = rel
        out["angle_error"] = angle_error(frames, basis, rmat)
        view = view_axes(basis, rmat)
    truth = coaxial_truth(model, frames, stackings)
    out["coaxial_3d"] = len(truth)
    if truth:
        kept = sum(drawn_in_line(frames, pos, a, b) for a, b in truth)
        out["coaxial_in_line"] = kept / len(truth)
        links = stack_links(model)
        sid = [st.sid for st in frames.stems]
        out["coaxial_joined"] = sum(
            frozenset({(sid[a[0]], a[1]), (sid[b[0]], b[1])}) in links for a, b in truth
        )
    rounded = {
        key: (round(value, 3) if isinstance(value, float) else value)
        for key, value in out.items()
    }
    return rounded, view
