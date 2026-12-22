"""Where the ladders go: the view, then each stack at its projected position.

Each stack is a rigid ladder placed at the 2D projection of its 3D centre,
its angle snapped to 0/90 degrees (45 when upright it would clash).  The
drawing is then scaled up and nudged until no two ladders collide, and each
ladder is flipped about its own axis so that loop chords do not cross.  Cn
assemblies are laid out as a ring of protomer tiles, each tile in its own best
view, its ladders on the 45-degree grid of the protomer's frame.
"""

from __future__ import annotations

import math

import numpy as np

from utils.layout3d.constants import DIAGONAL_CLASH, UNIT_PER_A
from utils.layout3d.geometry import (
    SegmentIndex,
    hull_edges,
    near_body_pairs,
    rot,
    snap,
    upright,
)
from utils.layout3d.helices import Stack
from utils.layout3d.model import Model
from utils.layout3d.symmetry import (
    SymMap,
    Symmetry,
    assign_orbits,
    copy_stack,
    shift_nt,
)


def choose_view(stacks: list[Stack], sym: Symmetry | None):
    """Orthonormal (e1, e2, normal): the plane that keeps helix axes in-plane.

    The normal is the direction of least helix orientation plus spread of
    helix centres (orientation tensor + weighted covariance); for a symmetric
    assembly it is the symmetry axis.
    """
    if sym is not None:
        nrm = sym.axis
    elif len(stacks) < 2:  # nothing to orient: a fixed view
        if not stacks:
            nrm = np.array([0.0, 0.0, 1.0])
        else:
            ax = stacks[0].axis
            nrm = np.cross(ax, [1.0, 0, 0] if abs(ax[0]) < 0.9 else [0, 1.0, 0])
        nrm = nrm / np.linalg.norm(nrm)
    else:
        tensor = np.zeros((3, 3))
        centres, w = [], []
        for k in stacks:
            tensor += k.length * np.outer(k.axis, k.axis) + 1e-6 * np.eye(3)
            centres.append(k.center)
            w.append(max(k.length, 1))
        centres, w = np.array(centres), np.array(w, float)
        mu = (w[:, None] * centres).sum(0) / w.sum()
        cov = ((w[:, None] * (centres - mu)).T @ (centres - mu)) / w.sum()
        spread = cov / np.trace(cov) if np.trace(cov) > 0 else 0
        nrm = np.linalg.eigh(tensor / np.trace(tensor) + spread)[1][:, 0]
    e1 = np.cross(nrm, [1, 0, 0] if abs(nrm[0]) < 0.9 else [0, 1, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(nrm, e1)
    return e1, e2, nrm


class _Placer:
    """Moves rigid ladders until they are separated, keeping their projected layout."""

    def __init__(self, model: Model, stacks: list[Stack], sym, orbits):
        self.model, self.stacks, self.sym, self.orbits = model, stacks, sym, orbits
        self.by_nt: dict = {}

    def symmetrise(self):
        """Average every orbit onto its symmetric positions."""
        if not self.sym:
            return
        n = self.sym.n
        for members in self.orbits.values():
            if len(members) < 2:
                continue
            acc = np.zeros(2)
            for k in members:
                acc += rot(-k.owner * 2 * math.pi / n) @ k.pos
            acc /= len(members)
            for k in members:
                k.pos = rot(k.owner * 2 * math.pi / n) @ acc

    @staticmethod
    def body(k: Stack, p=None):
        """Drawing coordinates of every nucleotide of ladder k (at position p)."""
        return np.array(list(k.local.values())) @ rot(k.theta).T + (
            k.pos if p is None else p
        )

    def nt_xy(self, nt):
        """Drawing position of a ladder nucleotide."""
        k = self.by_nt[nt]
        return rot(k.theta) @ np.array(k.local[nt]) + k.pos

    def total_overlap(self, scale):
        """Summed intrusion (below 1.6 units) between ladders at the given scale."""
        pts = [self.body(k, k.pos * scale) for k in self.stacks]
        tot = 0.0
        for a, b in near_body_pairs(pts, 1.6):
            dmin = np.min(np.linalg.norm(pts[a][:, None] - pts[b][None], axis=2))
            tot += max(0.0, 1.6 - dmin)
        return tot

    def collide(self, move, gap=1.7):
        """Add pushes separating ladders closer than gap; returns the worst intrusion."""
        pts = [self.body(k) for k in self.stacks]
        worst = 0.0
        for a, b in near_body_pairs(pts, gap):
            diff = pts[a][:, None] - pts[b][None]
            dist = np.linalg.norm(diff, axis=2)
            q = np.unravel_index(np.argmin(dist), dist.shape)
            dmin = dist[q]
            if dmin < gap:
                worst = max(worst, gap - dmin)
                dirv = diff[q] / dmin if dmin > 1e-6 else np.array([1.0, 0.0])
                push = (gap - dmin) * 0.5 * dirv
                move[self.stacks[a].kid] += push
                move[self.stacks[b].kid] -= push
        return worst

    def fit_scale(self) -> float:
        """Smallest uniform scale (up to 1.8) at which the ladders barely overlap."""
        scale = 1.0
        for s in np.arange(1.0, 1.81, 0.05):
            scale = s
            if self.total_overlap(s) < 0.5:
                break
        return scale

    def intrusion(self, k: Stack, scale: float, gap=1.6) -> float:
        """Summed intrusion (below gap) of ladder k into the others at the given scale."""
        mine = self.body(k, k.pos * scale)
        lo, hi = mine.min(0) - gap, mine.max(0) + gap
        tot = 0.0
        for other in self.stacks:
            if other is k:
                continue
            pts = self.body(other, other.pos * scale)
            if np.any(pts.max(0) < lo) or np.any(pts.min(0) > hi):
                continue
            dmin = np.min(np.linalg.norm(mine[:, None] - pts[None], axis=2))
            tot += max(0.0, gap - dmin)
        return tot

    def keep_diagonals(self, diagonal: dict):
        """Turn upright ladders back to 45 degrees where upright they would clash.

        ``diagonal`` maps the id of each clearly diagonal stack to its 45-degree
        angle; those ladders stand upright now.  One keeps its diagonal only if
        that takes it at least DIAGONAL_CLASH out of the other ladders, at the
        scale the drawing would be blown up to.  Longest ladders decide first.
        """
        if not diagonal:
            return
        scale = self.fit_scale()
        for k in sorted(self.stacks, key=lambda k: -k.length):
            if k.kid not in diagonal:
                continue
            straight = self.intrusion(k, scale)
            if straight <= DIAGONAL_CLASH:
                continue
            theta = k.theta
            k.theta = diagonal[k.kid]
            if self.intrusion(k, scale) > straight - DIAGONAL_CLASH:
                k.theta = theta

    def scale_up(self) -> float:
        """Uniform scale-up: keeps the projected geometry exactly."""
        scale = self.fit_scale()
        for k in self.stacks:
            k.pos = k.pos * scale
            k.proj_center = k.proj_center * scale
        self.by_nt = {nt: k for k in self.stacks for nt in k.local}
        return scale

    def links(self):
        """Backbone connections between two different ladders: (a, b, m, ka, kb)."""
        for a_nt, b_nt, m in self.model.connections:
            ka, kb = self.by_nt.get(a_nt), self.by_nt.get(b_nt)
            if ka is None or kb is None or ka is kb:
                continue
            yield a_nt, b_nt, m, ka, kb

    def nudge(self):
        """Separate colliding ladders, keep backbone-connected ones close."""
        target = {k.kid: k.pos.copy() for k in self.stacks}
        for it in range(400):
            move = {k.kid: np.zeros(2) for k in self.stacks}
            worst = self.collide(move)
            for a_nt, b_nt, m, ka, kb in self.links():
                pa, pb = self.nt_xy(a_nt), self.nt_xy(b_nt)
                d = np.linalg.norm(pb - pa)
                slack = 0.8 * m + 1.5
                if d > slack:
                    f = 0.015 * (d - slack) * (pb - pa) / d
                    move[ka.kid] += f
                    move[kb.kid] -= f
            for k in self.stacks:
                move[k.kid] += 0.01 * (target[k.kid] - k.pos)
                k.pos = k.pos + move[k.kid]
            self.symmetrise()
            if worst < 0.05 and it > 60:
                break

    def _all_segments(self) -> SegmentIndex:
        segs, owners = [], []
        for k in self.stacks:
            for e in hull_edges(self.body(k)):
                segs.append(e)
                owners.append(frozenset([k.kid]))
        for a_nt, b_nt, _, ka, kb in self.links():
            segs.append((self.nt_xy(a_nt), self.nt_xy(b_nt)))
            owners.append(frozenset([ka.kid, kb.kid]))
        return SegmentIndex(segs, owners=owners)

    def _own_segments(self, members, incident):
        """Hull edges of the ladders in members and the loop chords that touch them."""
        segs, length, seen = [], 0.0, set()
        for k in members:
            segs += hull_edges(self.body(k))
            for a_nt, b_nt, m in incident[k.kid]:
                if (a_nt, b_nt) in seen:
                    continue
                seen.add((a_nt, b_nt))
                pa, pb = self.nt_xy(a_nt), self.nt_xy(b_nt)
                segs.append((pa, pb))
                length += max(0.0, float(np.linalg.norm(pa - pb)) - 0.8 * m)
        return segs, length

    def flip(self):
        """Flip ladders about their axes: first untangle loop chords, then shorten them."""
        incident = {k.kid: [] for k in self.stacks}
        for a_nt, b_nt, m, ka, kb in self.links():
            incident[ka.kid].append((a_nt, b_nt, m))
            incident[kb.kid].append((a_nt, b_nt, m))

        def score(members, kid, index):
            segs, length = self._own_segments(members, incident)
            crossing = sum(index.crossings([s], skip_owner=kid) for s in segs)
            return crossing, length

        for _ in range(3):
            index = (
                self._all_segments()
            )  # rebuilt each pass; the flipped ladder is skipped
            todo = (
                self.stacks
                if not self.sym
                else [k for k in self.stacks if k.owner == 0]
            )
            for k in todo:
                members = self.orbits.get(k.orbit, [k]) if self.sym else [k]
                kid = next(iter({x.kid for x in members}))
                before = score(members, kid, index)
                for x in members:
                    x.local = {nt: (t, -s) for nt, (t, s) in x.local.items()}
                if score(members, kid, index) >= before:
                    for x in members:
                        x.local = {nt: (t, -s) for nt, (t, s) in x.local.items()}

    def separate(self):
        """Hard pass: no two ladders may touch."""
        for _ in range(600):
            move = {k.kid: np.zeros(2) for k in self.stacks}
            worst = self.collide(move, gap=1.8)
            for k in self.stacks:
                k.pos = k.pos + move[k.kid]
            self.symmetrise()
            if worst < 0.02:
                break


def _grid_turn(model: Model, stacks: list[Stack], base) -> np.ndarray:
    """In-plane rotation (and mirror) aligning helices with the 45/90 grid.

    Among the grid symmetries, the one putting P1 at the bottom with its 5'
    strand on the left wins.
    """
    mol, stems = model.mol, model.stems
    best, bcost = 0.0, 1e18
    for deg in range(0, 90):
        a = math.radians(deg)
        cost = sum(
            k.length * k.inplane * math.sin(2 * (k.theta + a)) ** 2 for k in stacks
        )
        if cost < bcost:
            best, bcost = a, cost
    p1 = min(stacks, key=lambda k: min(stems[s].bps[0][0] for s, _ in k.items))
    s1 = min((stems[s] for s, _ in p1.items), key=lambda st: st.bps[0][0])
    i5, j3 = s1.bps[0]
    allc = np.array([k.center for k in stacks])
    best_score, turn = -1e18, np.eye(2)
    for q in range(4):
        for mirror in (False, True):
            m2 = rot(best + q * math.pi / 2)
            if mirror:
                m2 = np.diag([-1.0, 1.0]) @ m2
            cy = np.mean([m2 @ base(c) for c in allc], 0)[1]
            y1 = (m2 @ base(p1.center))[1]
            dx = (m2 @ base(mol.res[j3].c1))[0] - (m2 @ base(mol.res[i5].c1))[0]
            score = (cy - y1) + 0.2 * dx
            if score > best_score:
                best_score, turn = score, m2
    return turn


def place(model: Model, stacks: list[Stack], view, sym: Symmetry | None):
    """Place every stack of ``stacks`` in the plane ``view``; returns (orbits, projector).

    The projector maps a 3D point to drawing coordinates as the stacks were
    projected before nudging.
    """
    e1, e2, _ = view
    origin3 = sym.point if sym else np.zeros(3)

    def base(x):
        return np.array([(x - origin3) @ e1, (x - origin3) @ e2]) * UNIT_PER_A

    if not stacks:  # no helices: the strands are laid out by the loop stage alone
        return {}, base
    for k in stacks:
        k.pos = base(k.center)
        a2 = np.array([k.axis @ e1, k.axis @ e2])
        k.inplane = float(np.linalg.norm(a2))
        k.theta = math.atan2(a2[1], a2[0])
    turn = np.eye(2)
    orbits: dict[tuple, list[Stack]] = {}
    diagonal = {}  # stack id -> 45-degree angle, for clearly diagonal stacks
    if sym:
        orbits = assign_orbits(model.mol, model.stems, stacks, sym)
        ref = [k for k in stacks if k.owner == 0]
        c0 = np.mean([k.pos for k in ref], 0)
        phi0 = math.atan2(c0[1], c0[0])
        for k in stacks:
            k.proj_center, k.proj_theta = k.pos.copy(), k.theta
            frame = (
                phi0 + k.owner * 2 * math.pi / sym.n
            )  # protomer q's radial direction
            k.theta = frame + snap(k.theta - frame)
    else:
        turn = _grid_turn(model, stacks, base)
        for k in stacks:
            k.pos = turn @ k.pos
            d = turn @ np.array([math.cos(k.theta), math.sin(k.theta)])
            k.theta = math.atan2(d[1], d[0])
            k.proj_center, k.proj_theta = k.pos.copy(), k.theta
            grid = snap(k.theta)
            k.theta = upright(k.theta)
            if abs(math.remainder(grid, math.pi / 2)) > 1e-6:
                diagonal[k.kid] = grid
    placer = _Placer(model, stacks, sym, orbits)
    placer.keep_diagonals(diagonal)
    placer.symmetrise()
    scale = placer.scale_up()
    placer.nudge()
    placer.flip()
    placer.separate()

    def projector(x):
        return turn @ base(x) * scale

    return orbits, projector


def _tile_stacks(model: Model, orbits: dict) -> list[Stack]:
    """One protomer's stacks, with helix orbits seen in >= n/2 protomers imposed on all.

    Rarer orbits are modelling asymmetry and are drawn as contacts, not
    ladders.  Every nucleotide belongs to one ladder only.
    """
    sym = model.sym
    tile0 = []
    for members in orbits.values():
        if 2 * len(members) < sym.n:
            continue
        k0 = next((k for k in members if k.owner == 0), None)
        if k0 is None:
            k0 = copy_stack(model.mol, model.stems, members[0], -members[0].owner, sym)
        if k0 is not None:
            tile0.append(k0)
    seen, unique = set(), []
    for k in tile0:
        if any(nt in seen for nt in k.local):
            continue
        seen |= set(k.local)
        unique.append(k)
    for q, k in enumerate(unique):
        k.kid = q
    return unique


def _tile_links(model: Model, stacks: list[Stack], xy0: dict):
    """(p, p'): points of tile 0 that the ring rotation should bring close together."""
    mol, sym = model.mol, model.sym
    by_nt = {nt: k for k in stacks for nt in k.local}

    def to_tile0(nt):
        k = by_nt[nt]
        return k.owner, (nt if k.owner == 0 else shift_nt(mol, sym, nt, -k.owner))

    pairs = []
    for a, b, _ in model.connections:
        if a not in by_nt or b not in by_nt:
            continue
        (qa, a0), (qb, b0) = to_tile0(a), to_tile0(b)
        if a0 not in xy0 or b0 not in xy0:
            continue
        dq = (qb - qa) % sym.n
        if dq == 1:
            pairs.append((xy0[b0], xy0[a0]))
        elif dq == sym.n - 1:
            pairs.append((xy0[a0], xy0[b0]))
    return pairs


def _clear_centre(tile_pts: np.ndarray, rmat: np.ndarray, c0, d, n: int):
    """Push the ring centre out from c0 along d until the rotated tiles clear each other."""
    span = float(np.ptp(tile_pts, axis=0).max())
    c = c0
    for lam in np.arange(0.0, 4 * span + 20, 0.25):
        c = c0 + lam * d
        img = tile_pts
        for _ in range(1, n):
            img = (rmat @ (img - c).T).T + c
            if np.min(np.linalg.norm(tile_pts[:, None] - img[None], axis=2)) < 1.9:
                break
        else:
            return c
    return c


def _ring_centre(tile_pts: np.ndarray, pairs: list, n: int):
    """(sign, centre) of the ring rotation: backbone steps between tiles short, tiles apart."""
    centroid = tile_pts.mean(0)
    best_resid, best_sgn, best_c = math.inf, 1, None
    for sgn in (1, -1):
        rmat = rot(sgn * 2 * math.pi / n)
        if pairs:
            rhs = np.mean([pp - rmat @ p for p, pp in pairs], 0)
            c0 = np.linalg.solve(np.eye(2) - rmat, rhs)
        else:
            c0 = centroid + np.array([0.0, -30.0])
        d = c0 - centroid
        d = d / (np.linalg.norm(d) + 1e-9)
        c = _clear_centre(tile_pts, rmat, c0, d, n)
        resid = sum(np.linalg.norm(rmat @ (p - c) + c - pp) for p, pp in pairs)
        if resid < best_resid:
            best_resid, best_sgn, best_c = resid, sgn, c
    return best_sgn, best_c


def place_cn_tiled(model: Model):
    """Cn assembly as a ring of tiles: each protomer in its own best view.

    One protomer (with the intermolecular helices it owns) is laid out like a
    monomer, viewed along the direction that keeps its own helices in-plane.
    Its copies are then placed by a 2D rotation by 2*pi/n about a centre c,
    chosen so that the backbone steps that cross between neighbouring tiles
    are as short as possible, and pushed outwards until tiles do not collide.
    Returns (orbits, projector of tile 0, SymMap); ``model.stacks`` is replaced
    by the ring.
    """
    sym, stacks = model.sym, model.stacks
    orbits = assign_orbits(model.mol, model.stems, stacks, sym)
    tile0 = _tile_stacks(model, orbits)
    e1, e2, nrm = choose_view(tile0, None)
    centre = np.mean([k.center for k in tile0], 0) - sym.point
    outward = centre - sym.axis * (centre @ sym.axis)
    # same side as the axial view, else from outside
    ref = sym.axis if abs(nrm @ sym.axis) > 0.3 else outward
    if nrm @ ref < 0:
        nrm, e2 = -nrm, -e2
    _, projector = place(model, tile0, (e1, e2, nrm), None)
    xy0 = {
        nt: rot(k.theta) @ np.array(loc) + k.pos
        for k in tile0
        for nt, loc in k.local.items()
    }
    pairs = _tile_links(model, stacks, xy0)
    sgn, c = _ring_centre(np.array(list(xy0.values())), pairs, sym.n)
    step = sgn * 2 * math.pi / sym.n
    out = list(tile0)
    claimed = {nt for k in tile0 for nt in k.local}
    for k0 in tile0:
        for q in range(1, sym.n):
            k = copy_stack(model.mol, model.stems, k0, q, sym)
            if k is None:
                continue
            if any(nt in claimed for nt in k.local):
                continue  # a nucleotide belongs to one ladder only
            claimed |= set(k.local)
            k.kid = len(out)
            k.pos = rot(q * step) @ (k0.pos - c) + c
            k.theta = k0.theta + q * step
            k.proj_center, k.proj_theta = k0.proj_center, k0.proj_theta
            k.rep, k.q = k0.kid, q
            out.append(k)
    for k0 in tile0:
        k0.rep, k0.q = k0.kid, 0
    stacks[:] = out
    return orbits, projector, SymMap(c, step)
