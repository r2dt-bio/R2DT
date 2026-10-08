"""Cn and Dn symmetry of homo-oligomeric assemblies.

Identical chains are superposed on the first one; the rotation axes give the
principal n-fold axis, and the chains are ordered round it.  A Dn cage is laid
out as a Cn ring whose tiles are the 2-fold-related pairs of chains.
"""

from __future__ import annotations

import math
from collections import Counter
from typing import NamedTuple

import numpy as np

from utils.layout3d.geometry import kabsch, rot, signed_angle
from utils.layout3d.helices import Stack, Stem, stem_geometry
from utils.layout3d.structure import Structure


class Symmetry(NamedTuple):
    """Rotational symmetry of an assembly.

    ``tile[chain]`` is the position of the chain round the principal n-fold
    axis; ``role[chain]`` is 0 for the first ring and 1 for its 2-fold image
    (Dn only).
    """

    n: int
    axis: np.ndarray
    point: np.ndarray
    tile: dict
    role: dict

    @property
    def dihedral(self) -> bool:
        """True for a Dn cage (two rings)."""
        return any(self.role.values())

    @property
    def label(self) -> str:
        """Point group, e.g. "C5" or "D3"."""
        return ("D%d" if self.dihedral else "C%d") % self.n


class SymMap:
    """2D image of the assembly symmetry: rotation by q * step about c."""

    def __init__(self, c, step: float):
        self.c, self.step = np.asarray(c, float), step

    def pt(self, q: int, p) -> np.ndarray:
        """Image of point p after q steps."""
        return rot(q * self.step) @ (np.asarray(p) - self.c) + self.c

    def vec(self, q: int, v) -> np.ndarray:
        """Image of vector v after q steps."""
        return rot(q * self.step) @ np.asarray(v)


def _largest_identical_group(mol: Structure) -> list[str]:
    seqs: dict[str, list[str]] = {}
    for ch in mol.chains:
        seq = "".join(r.one for r in mol.res if r.chain == ch)
        seqs.setdefault(seq, []).append(ch)
    return max(seqs.values(), key=len)


class _Superposer:
    """Superpositions between chains of the same sequence, on shared residues."""

    def __init__(self, mol: Structure, group: list[str]):
        self.coords = {
            ch: {(r.num, r.icode): r.c1 for r in mol.res if r.chain == ch}
            for ch in group
        }

    def __call__(self, a: str, b: str):
        common = [k for k in self.coords[a] if k in self.coords[b]]
        return kabsch(
            np.array([self.coords[a][k] for k in common]),
            np.array([self.coords[b][k] for k in common]),
        )


def _rotations(superpose: _Superposer, group: list[str]) -> dict:
    """chain -> (R, t, unit axis, angle in degrees) superposing group[0] on it."""
    rots = {}
    for ch in group[1:]:
        rmat, t = superpose(group[0], ch)
        w, v = np.linalg.eig(rmat)
        ax = np.real(v[:, np.argmin(np.abs(w - 1))])
        ang = math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(rmat) - 1) / 2))))
        rots[ch] = (rmat, t, ax / np.linalg.norm(ax), ang)
    return rots


def _main_axis(rots: dict) -> np.ndarray:
    """Mean axis of the proper (< 170 deg) rotations, all oriented the same way."""
    proper = [c for c in rots if rots[c][3] < 170]
    ref_axes = [rots[c][2] for c in (proper or list(rots)[:1])]
    axis = np.zeros(3)
    for a in ref_axes:
        axis += a if a @ ref_axes[0] >= 0 else -a
    axis /= np.linalg.norm(axis)
    return axis


def _ring_order(superpose, ring: list[str], first: str, axis, n: int):
    """Chains of one ring ordered by rotation angle, or None if not evenly spaced."""
    step = 2 * math.pi / n
    ang = {first: 0.0}
    for ch in ring:
        if ch != first:
            ang[ch] = signed_angle(superpose(first, ch)[0], axis)
    out = sorted(ring, key=lambda ch: ang[ch])
    for q, ch in enumerate(out):
        off = abs(((ang[ch] - q * step + math.pi) % (2 * math.pi)) - math.pi)
        if off > math.radians(12):
            return None
    return out


def detect_symmetry(mol: Structure) -> Symmetry | None:
    """Cn or Dn symmetry among identical chains, or None."""
    group = _largest_identical_group(mol)
    if len(group) < 2:
        return None
    superpose = _Superposer(mol, group)
    c0 = group[0]
    rots = _rotations(superpose, group)
    axis = _main_axis(rots)
    ring_a = [c0] + [
        c for c, rt in rots.items() if abs(rt[2] @ axis) > math.cos(math.radians(15))
    ]
    ring_b = [c for c in group if c not in ring_a]
    n = len(ring_a)
    if ring_b and len(ring_b) != n:
        return None
    if n == 1:
        return None
    lhs = np.vstack([np.eye(3) - rots[c][0] for c in ring_a[1:]])
    rhs = np.concatenate([rots[c][1] for c in ring_a[1:]])
    point = np.linalg.lstsq(lhs, rhs, rcond=None)[0]
    point -= axis * (point @ axis)
    order_a = _ring_order(superpose, ring_a, c0, axis, n)
    if order_a is None:
        return None
    tile = {ch: q for q, ch in enumerate(order_a)}
    role = {ch: 0 for ch in order_a}
    if ring_b:
        cent = {ch: np.mean(list(superpose.coords[ch].values()), 0) for ch in group}
        b0 = min(ring_b, key=lambda ch: np.linalg.norm(cent[ch] - cent[c0]))
        order_b = _ring_order(superpose, ring_b, b0, axis, n)
        if order_b is None:
            return None
        for q, ch in enumerate(order_b):
            tile[ch], role[ch] = q, 1
    return Symmetry(n, axis, point, tile, role)


def assign_orbits(
    mol: Structure, stems: list[Stem], stacks: list[Stack], sym: Symmetry
):
    """Owner protomer of every stack, and stacks grouped into symmetry orbits."""
    orbits: dict[tuple, list[Stack]] = {}
    for k in stacks:
        # owner: the protomer contributing most nucleotides to the stack
        count = Counter(
            mol.res[x].chain for sid, _ in k.items for bp in stems[sid].bps for x in bp
        )
        k.owner = sym.tile.get(count.most_common(1)[0][0], 0)
    for k in stacks:
        sig = set()
        for sid, _ in k.items:
            for i, j in stems[sid].bps:
                ri, rj = mol.res[i], mol.res[j]
                di = (
                    (sym.tile.get(ri.chain, 0) - k.owner) % sym.n,
                    sym.role.get(ri.chain, 0),
                )
                dj = (
                    (sym.tile.get(rj.chain, 0) - k.owner) % sym.n,
                    sym.role.get(rj.chain, 0),
                )
                sig.add(tuple(sorted([(ri.num, di), (rj.num, dj)])))
        k.orbit = tuple(sorted(sig))
        orbits.setdefault(k.orbit, []).append(k)
    return orbits


def shift_nt(mol: Structure, sym: Symmetry, nt: int, q: int) -> int | None:
    """The copy of nucleotide nt in the tile q steps further round the ring."""
    inv = {(v, sym.role[ch]): ch for ch, v in sym.tile.items()}
    r = mol.res[nt]
    if r.chain not in sym.tile:
        return None
    chain = inv[((sym.tile[r.chain] + q) % sym.n, sym.role[r.chain])]
    return mol.key.get((chain, r.num, r.icode))


def copy_stack(
    mol: Structure, stems: list[Stem], k: Stack, q: int, sym: Symmetry
) -> Stack | None:
    """The symmetry copy of stack k, q protomers further round (new Stem objects)."""
    items = []
    for sid, o in k.items:
        bps = []
        for i, j in stems[sid].bps:
            iq, jq = shift_nt(mol, sym, i, q), shift_nt(mol, sym, j, q)
            if iq is None or jq is None:
                return None
            bps.append((iq, jq))
        name = stems[sid].name if (k.owner + q) % sym.n == 0 else ""
        st = Stem(len(stems), bps, name=name)
        stem_geometry(mol, st)
        stems.append(st)
        items.append((st.sid, o))
    local = {}
    for nt, loc in k.local.items():
        nq = shift_nt(mol, sym, nt, q)
        if nq is None:
            return None
        local[nq] = loc
    c = Stack(-1, items, axis=k.axis, center=k.center, local=local, length=k.length)
    c.loops = [(sid, [shift_nt(mol, sym, x, q) for x in loop]) for sid, loop in k.loops]
    c.owner = (k.owner + q) % sym.n
    c.orbit = k.orbit
    return c
