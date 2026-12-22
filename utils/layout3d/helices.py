"""Stems, coaxial stacks and the rigid ladder drawn for each stack.

A stem is a run of stacked base pairs (canonical pairs, extended through
non-canonical pairs flanked by a canonical run).  Stems whose ends stack in
3D are joined into coaxial stacks; each stack is drawn as one rigid ladder in
its own (t, s) frame: t along the stack, s across it.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from utils.layout3d.constants import PAIR_WIDTH
from utils.layout3d.geometry import along_curve, arc_curve
from utils.layout3d.structure import CANONICAL, Structure, ring_normal


@dataclass
class Stem:
    """A run of stacked base pairs, outermost pair first."""

    sid: int
    bps: list  # [(i, j)]: i on the 5' strand
    c: np.ndarray | None = None  # base-pair centres
    u: np.ndarray | None = None  # unit axis, bps[0] -> bps[-1]
    name: str = ""


@dataclass
class Stack:  # pylint: disable=too-many-instance-attributes
    """Coaxially stacked stems drawn as one rigid ladder.

    ``items`` lists (stem id, orient): orient +1 when the stem runs
    bps[0] -> bps[-1] along +t.  ``local`` maps nucleotides to ladder
    coordinates (t, s); ``pos`` and ``theta`` place the ladder in the drawing.
    """

    kid: int
    items: list
    axis: np.ndarray | None = None
    center: np.ndarray | None = None
    local: dict = field(default_factory=dict)  # nt idx -> (t, s)
    loops: list = field(
        default_factory=list
    )  # [(sid or None, [nts])] drawn with the ladder
    length: float = 0
    # 2D state
    pos: np.ndarray | None = None
    theta: float = 0.0
    inplane: float = float("nan")  # length of the projected unit axis
    proj_center: np.ndarray | None = None  # position before collision nudging
    proj_theta: float = 0.0  # angle before snapping
    # symmetric layouts
    owner: int = 0  # protomer index
    orbit: tuple | None = None
    rep: int | None = None  # the tile-0 stack this one copies
    q: int = 0  # rotation steps from its representative


def _canonical_partners(mol: Structure) -> dict[int, int]:
    partner: dict[int, int] = {}
    for i, j, lw in mol.pairs:
        if lw != "cWW" or mol.res[i].one + mol.res[j].one not in CANONICAL:
            continue
        if i in partner or j in partner:
            continue
        partner[i], partner[j] = j, i
    return partner


def _in_run(mol: Structure, partner: dict[int, int], i: int) -> bool:
    """Is the pair of i stacked on a neighbouring pair in the same run?"""
    j = partner.get(i)
    if j is None:
        return False
    ni, pj, pi_, nj = mol.next[i], mol.prev[j], mol.prev[i], mol.next[j]
    return (ni is not None and pj is not None and partner.get(ni) == pj) or (
        pi_ is not None and nj is not None and partner.get(pi_) == nj
    )


def _extend_noncanonical(mol: Structure, partner: dict[int, int]) -> None:
    """Add non-canonical pairs stacked inside a helix (sheared GA, mismatches).

    Only a helix of at least two canonical pairs is extended: an isolated
    tertiary Watson-Crick pair (tRNA G19-C56) must not grow into a helix.
    """
    anchored = {i for i in partner if _in_run(mol, partner, i)}
    for _ in range(2):
        for i, j, _lw in mol.pairs:
            if i in partner or j in partner or mol.seq_gap(i, j) == 0:
                continue
            ni, pi_, nj, pj = mol.next[i], mol.prev[i], mol.next[j], mol.prev[j]
            flanked = (
                pi_ in anchored and nj is not None and partner.get(pi_) == nj
            ) or (ni in anchored and pj is not None and partner.get(ni) == pj)
            if flanked:
                partner[i], partner[j] = j, i
                anchored |= {i, j}


def find_stems(mol: Structure) -> tuple[list[Stem], dict[int, int]]:
    """Stems of stacked pairs, and the partner of every paired nucleotide."""
    partner = _canonical_partners(mol)
    _extend_noncanonical(mol, partner)
    bps = sorted((i, j) for i, j in partner.items() if i < j)
    bpset = set(bps)

    def inward(i, j):
        ni, pj = mol.next[i], mol.prev[j]
        if ni is None or pj is None or not mol.bonded[i] or not mol.bonded[pj]:
            return None
        return (ni, pj) if (ni, pj) in bpset else None

    starts = set(bps)
    for bp in bps:
        nx = inward(*bp)
        if nx:
            starts.discard(nx)
    stems = []
    for bp in bps:
        if bp not in starts:
            continue
        run = [bp]
        while (nx := inward(*run[-1])) is not None:
            run.append(nx)
        stems.append(Stem(len(stems), run))
    return stems, partner


def stem_geometry(mol: Structure, st: Stem) -> None:
    """Pair centres and the helix axis (mean base normal, oriented 5' end -> 3' end)."""
    st.c = np.array([(mol.res[i].c1 + mol.res[j].c1) / 2 for i, j in st.bps])
    if len(st.bps) >= 2:
        ref = st.c[-1] - st.c[0]
    else:
        i, _ = st.bps[0]
        nx = mol.next[i]
        if nx is not None:
            ref = mol.res[nx].c1 - mol.res[i].c1
        else:
            ref = np.array([0.0, 0.0, 1.0])
    u = np.zeros(3)
    for i, j in st.bps:
        for x in (i, j):
            nv = ring_normal(mol.res[x])
            if nv is not None:
                u += nv * (1.0 if nv @ ref >= 0 else -1.0)
    norm = np.linalg.norm(u)
    st.u = u / norm if norm > 0 else ref / np.linalg.norm(ref)


def doubles_back(mol: Structure, by_sid: dict, end_a: tuple, end_b: tuple) -> bool:
    """Would stacking end ``end_a`` = (stem, 0|1) on ``end_b`` make a strand double back?

    In a straight ladder a linker leaving the interface pair of one stem must
    enter the other stem at its interface pair; if the first nucleotide of the
    other stem it reaches lies further in (as in a kissing loop), the drawn
    strand would have to run back past that pair.
    """
    stem_a, stem_b = by_sid[end_a[0]], by_sid[end_b[0]]
    pa = set(stem_a.bps[0] if end_a[1] == 0 else stem_a.bps[-1])
    pb = set(stem_b.bps[0] if end_b[1] == 0 else stem_b.bps[-1])
    in_a = {x for bp in stem_a.bps for x in bp}
    in_b = {x for bp in stem_b.bps for x in bp}
    helix = {x for st in by_sid.values() for bp in st.bps for x in bp}
    for here, own, other, near in ((pa, in_a, in_b, pb), (pb, in_b, in_a, pa)):
        for x in here:
            for step in (mol.next, mol.prev):
                y, hops = step[x], 0
                if y is None or y in own:
                    continue  # this way runs back into the same stem
                while y is not None and hops < 4 and y not in helix:
                    y, hops = step[y], hops + 1
                if y is not None and y in other and y not in near:
                    return True
    return False


def stacking_graph(stackings) -> dict[int, set[int]]:
    """Adjacency of the base-stacking contacts: nt -> nts stacked on it."""
    graph: dict[int, set[int]] = {}
    for pair in stackings:
        x, y = tuple(pair)
        graph.setdefault(x, set()).add(y)
        graph.setdefault(y, set()).add(x)
    return graph


def stacking_path(
    graph: dict, pair_a, pair_b, blocked: set, max_len: int
) -> int | None:
    """Fewest stacking contacts leading from a base of ``pair_a`` to a base of ``pair_b``.

    The column may pass only through nucleotides outside ``blocked`` (helix
    nucleotides): 1 means the terminal pairs stack directly, 2 across one
    junction base, and so on.  None when there is no column of at most
    ``max_len`` contacts.
    """
    targets = set(pair_b)
    seen = set(pair_a)
    frontier = set(pair_a)
    for length in range(1, max_len + 1):
        grown = set()
        for x in frontier:
            for y in graph.get(x, ()):
                if y in targets:
                    return length
                if y in seen or y in blocked:
                    continue
                seen.add(y)
                grown.add(y)
        if not grown:
            return None
        frontier = grown
    return None


# Evidence that two helix ends stack coaxially, best first: their terminal
# pairs stack directly (rank 1), across one junction base (2), or through a
# column of two or three stacked junction nucleotides (3, 4) -- e.g. P6 on P4
# in the Tetrahymena intron, across G215, C216 and C217.  Without a stacking
# column (NO_COLUMN) only geometry speaks.  Stronger evidence tolerates more:
# rank -> (max angle between the axes in degrees, max lateral offset and max
# distance between the terminal pairs in angstrom).
NO_COLUMN = 5
MAX_COLUMN = 4
COAXIAL_LIMITS = {
    1: (70.0, 11.0, 14.0),
    2: (50.0, 11.0, 14.0),
    3: (35.0, 16.0, 24.0),
    4: (35.0, 16.0, 24.0),
    NO_COLUMN: (45.0, 8.0, 14.0),
}


def coaxial_evidence(rank: int, end_a: tuple, end_b: tuple):
    """(rank, score) of stacking helix end ``end_a`` on ``end_b``, or None.

    Ends are (stem id, which end, terminal-pair centre, outward axis,
    terminal pair); ``rank`` is their stacking evidence.  The score (lower is
    better) ranks candidates of the same evidence by distance and misalignment.
    """
    max_angle, max_lateral, max_dist = COAXIAL_LIMITS[rank]
    dv = end_b[2] - end_a[2]
    dist = float(np.linalg.norm(dv))
    align = float(-(end_a[3] @ end_b[3]))
    if dist > max_dist or align < math.cos(math.radians(max_angle)):
        return None
    if dv @ end_a[3] < -2 or -dv @ end_b[3] < -2:
        return None
    lateral = float(np.linalg.norm(dv - (dv @ end_a[3]) * end_a[3]))
    if lateral > max_lateral:
        return None
    return rank, dist + 8 * (1 - align)


def _evidence_ranks(mol: Structure, helices: list[Stem], ends: list) -> dict:
    """Stacking evidence rank of every pair of helix ends within reach."""
    graph = stacking_graph(mol.stackings)
    helix_nts = {x for st in helices for bp in st.bps for x in bp}
    reach = max(limit[2] for limit in COAXIAL_LIMITS.values())
    close = set()
    if len(ends) > 1:
        close = cKDTree(np.array([e[2] for e in ends])).query_pairs(reach)
    ranks = {}
    for a, b in sorted(close):
        if ends[a][0] != ends[b][0]:
            path = stacking_path(graph, ends[a][4], ends[b][4], helix_nts, MAX_COLUMN)
            ranks[(a, b)] = path or NO_COLUMN
    return ranks


def column_vetoes(ranks: dict) -> set:
    """End pairs whose stacking column is overruled by a more direct contact.

    A column (rank 3 or more) links two ends only when neither stacks more
    directly on some other helix end.  The kissing duplex between two hairpin
    loops stacks directly on both stems, so the stems themselves -- joined by
    a column of loop bases round the duplex -- are not coaxial (as in the
    RNA origami 7PTQ).  ``ranks`` maps (end, end) to evidence rank.
    """
    best: dict = {}
    for (a, b), rank in ranks.items():
        best[a] = min(best.get(a, NO_COLUMN), rank)
        best[b] = min(best.get(b, NO_COLUMN), rank)
    return {
        (a, b)
        for (a, b), rank in ranks.items()
        if 3 <= rank < NO_COLUMN and (rank > best[a] or rank > best[b])
    }


def _coaxial_candidates(mol: Structure, helices: list[Stem]) -> list:
    """Ranked ((rank, score), end, end) candidates for coaxial stacking, best first."""
    by_sid = {st.sid: st for st in helices}
    ends = []
    for st in helices:
        ends.append((st.sid, 0, st.c[0], -st.u, st.bps[0]))
        ends.append((st.sid, 1, st.c[-1], st.u, st.bps[-1]))
    ranks = _evidence_ranks(mol, helices, ends)
    vetoed = column_vetoes(ranks)
    cands = []
    for (a, b), rank in ranks.items():
        if (a, b) in vetoed:
            continue
        end_a, end_b = ends[a], ends[b]
        evidence = coaxial_evidence(rank, end_a, end_b)
        if evidence is None or doubles_back(mol, by_sid, end_a[:2], end_b[:2]):
            continue
        cands.append((evidence, end_a[:2], end_b[:2]))
    cands.sort(key=lambda c: c[0])
    return cands


def find_coaxial(mol: Structure, helices: list[Stem]) -> list[tuple]:
    """Pairs of helix ends ((stem, end), (stem, end)) drawn coaxially.

    Candidates are taken best first; every end stacks on at most one other
    end and stacks never close into a ring.
    """
    parent = {st.sid: st.sid for st in helices}

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    used, links = set(), []
    for _, ea, eb in _coaxial_candidates(mol, helices):
        if ea in used or eb in used or root(ea[0]) == root(eb[0]):
            continue
        used |= {ea, eb}
        parent[root(ea[0])] = root(eb[0])
        links.append((ea, eb))
    return links


def build_stacks(stems: list[Stem], helices: list[Stem], links) -> list[Stack]:
    """Chain the linked helices into stacks, each walked from one terminal stem."""
    link = {}
    for ea, eb in links:
        link[ea], link[eb] = eb, ea
    seen, stacks = set(), []
    for st in helices:
        if st.sid in seen:
            continue
        s, e, visited = st.sid, 0, {st.sid}
        while (s, e) in link:  # walk to a terminal stem of this stack
            t, et = link[(s, e)]
            if t in visited:
                break
            visited.add(t)
            s, e = t, 1 - et
        items, enter = [], e
        while True:
            items.append((s, 1 if enter == 0 else -1))
            seen.add(s)
            out = 1 - enter
            if (s, out) not in link:
                break
            t, et = link[(s, out)]
            if t in seen:
                break
            s, enter = t, et
        k = Stack(len(stacks), items)
        ax = sum(o * len(stems[i].bps) * stems[i].u for i, o in items)
        k.axis = ax / np.linalg.norm(ax)
        k.center = np.concatenate([stems[i].c for i, _ in items]).mean(0)
        stacks.append(k)
    return stacks


def hairpin_loop(mol: Structure, st: Stem, in_helix: set[int]) -> list[int] | None:
    """Nucleotides closed by the innermost pair of ``st``, if they form a plain hairpin."""
    i, j = st.bps[-1]
    gap = mol.seq_gap(i, j)
    if gap is None or gap == 0:
        return None
    inner = list(range(i + 1, j))
    if any(x in in_helix for x in inner):
        return None  # loop nucleotides belong to another helix (e.g. a kissing duplex)
    return inner


def _hairpin_host(mol: Structure, strand: list[int], hosts: list[Stem], kept: set):
    """Stem whose hairpin loop holds the whole strand, or None.

    Apart from the strand, the loop may hold nucleotides of short helices but
    none of the ``kept`` (longer) helices.
    """
    lo, hi = min(strand), max(strand)
    for st in hosts:
        i, j = st.bps[-1]
        if not i < lo <= hi < j or not mol.seq_gap(i, j):
            continue
        if all(x not in kept for x in range(i + 1, j)):
            return st.sid
    return None


def kissing_duplexes(mol: Structure, helices: list[Stem], max_bp: int) -> set[int]:
    """Ids of helices of at most ``max_bp`` pairs that join two hairpin loops.

    Curated diagrams keep both loops of a loop-loop kiss round and draw the
    kissing pairs as lines between them, so such a helix is not made a ladder.
    """
    kept = {x for st in helices if len(st.bps) > max_bp for bp in st.bps for x in bp}
    found = set()
    for st in helices:
        if len(st.bps) > max_bp:
            continue
        hosts = [h for h in helices if h is not st]
        ends = [
            _hairpin_host(mol, [bp[side] for bp in st.bps], hosts, kept)
            for side in (0, 1)
        ]
        if None not in ends and ends[0] != ends[1]:
            found.add(st.sid)
    return found


def loop_radius(count: int) -> float:
    """Radius of the circle through a closing pair and ``count`` loop nts at unit spacing."""
    lo, hi = max(0.51, PAIR_WIDTH / 2 + 1e-6), 200.0
    for _ in range(80):
        r = (lo + hi) / 2
        tot = (count + 1) * 2 * math.asin(min(1, 0.5 / r)) + 2 * math.asin(
            min(1, PAIR_WIDTH / 2 / r)
        )
        lo, hi = (r, hi) if tot > 2 * math.pi else (lo, r)
    return (lo + hi) / 2


def _c1_distance(mol: Structure, a: int, b: int) -> float:
    return np.linalg.norm(mol.res[a].c1 - mol.res[b].c1)


def _short_link(mol: Structure, a: int, b: int) -> int | None:
    """Nucleotides between two strand ends, if they are joined by at most 3."""
    g = mol.seq_gap(min(a, b), max(a, b))
    return g if g is not None and g <= 3 else None


def _same_side(mol: Structure, outer: tuple, inner: tuple) -> bool:
    """Does strand x of the outer pair continue as strand y of the next stem's pair?

    A strand that continues through the junction stays on its side of the
    ladder (otherwise its linker would have to cross the ladder); 3D decides
    only when neither pairing of the strand ends is joined by a short linker.
    """
    (xi, xj), (yi, yj) = outer, inner
    joined_same = [
        g for g in (_short_link(mol, xi, yi), _short_link(mol, xj, yj)) if g is not None
    ]
    joined_flip = [
        g for g in (_short_link(mol, xi, yj), _short_link(mol, xj, yi)) if g is not None
    ]
    if joined_same and not joined_flip:
        return True
    if joined_flip and not joined_same:
        return False
    if joined_same and joined_flip:
        return min(joined_same) <= min(joined_flip)
    return _c1_distance(mol, xi, yi) + _c1_distance(mol, xj, yj) <= _c1_distance(
        mol, xi, yj
    ) + _c1_distance(mol, xj, yi)


def _junction(mol: Structure, outer: tuple, inner: tuple, in_helix: set[int]):
    """How the ladder continues from pair ``outer`` to the next stem's pair ``inner``.

    Returns (same side, internal-loop strands as (first, last), longest strand).
    """
    same = _same_side(mol, outer, inner)
    (xi, xj), (yi, yj) = outer, inner
    sides = [(xi, yi), (xj, yj)] if same else [(xi, yj), (xj, yi)]
    strands, m = [], 0
    for a, b in sides:
        g = mol.seq_gap(min(a, b), max(a, b))
        if (
            g is not None
            and g > 0
            and all(x not in in_helix for x in range(min(a, b) + 1, max(a, b)))
        ):
            m = max(m, g)  # an internal-loop strand of any length needs its gap
            strands.append((min(a, b), max(a, b)))
    return same, strands, m


def _ladder_rows(mol: Structure, stems: list[Stem], k: Stack, in_helix: set[int]):
    """Put every base pair of the stack on the ladder; returns (length, hairpins, strands).

    hairpins: (sid, loop nts, closing i, closing j, direction), not yet centred;
    strands: (first, last) ends of internal-loop strands inside the stack.
    """
    t = 0.0
    prev = None
    hairpins, strands = [], []
    for sid, orient in k.items:
        st = stems[sid]
        bps = st.bps if orient > 0 else st.bps[::-1]
        if prev is None:
            sigma = 1
        else:
            same, found, m = _junction(mol, prev[0], bps[0], in_helix)
            sigma = prev[1] if same else -prev[1]
            strands += found
            t += 1 + min(m, 2)
        for q, (i, j) in enumerate(bps):
            k.local[i] = (t + q, sigma * PAIR_WIDTH / 2)
            k.local[j] = (t + q, -sigma * PAIR_WIDTH / 2)
        loop = hairpin_loop(mol, st, in_helix)  # at the inner end of this stem
        if loop is not None:
            direction = 1 if orient > 0 else -1
            ci, cj = k.local[st.bps[-1][0]], k.local[st.bps[-1][1]]
            hairpins.append((sid, loop, ci, cj, direction))
        t += len(bps) - 1
        prev = (bps[-1], sigma)
    return t, hairpins, strands


def _place_hairpin(k: Stack, loop: list[int], ci, cj, direction: int) -> None:
    """Hairpin loop nts on a circle through the closing pair, the long way round."""
    r = loop_radius(len(loop))
    h = math.sqrt(max(r * r - (PAIR_WIDTH / 2) ** 2, 0))
    cx, cy = ci[0] + direction * h, 0.5 * (ci[1] + cj[1])
    a0 = math.atan2(ci[1] - cy, ci[0] - cx)
    step = 2 * math.asin(min(1, 0.5 / r))
    # go the long way round: away from the partner nucleotide
    a1 = math.atan2(cj[1] - cy, cj[0] - cx)
    sgn = 1 if ((a1 - a0) % (2 * math.pi)) > math.pi else -1
    for q, nt in enumerate(loop, start=1):
        a = a0 + sgn * q * step
        k.local[nt] = (cx + r * math.cos(a), cy + r * math.sin(a))


def _place_strand(k: Stack, a: int, b: int) -> list[int] | None:
    """Internal-loop strand a..b: inline when it fits the gap, else an outward bulge."""
    run = list(range(a + 1, b))
    if (
        not run
        or a not in k.local
        or b not in k.local
        or any(x in k.local for x in run)
    ):
        return None
    pa, pb = np.array(k.local[a], float), np.array(k.local[b], float)
    m = len(run)
    gap = float(np.linalg.norm(pb - pa))
    if m + 1 <= gap + 1e-6:  # fits inline
        pts = [pa + (pb - pa) * (q + 1) / (m + 1) for q in range(m)]
    else:  # bulge away from the axis
        side = 1.0 if pa[1] > 0 else -1.0
        d = pb - pa
        left = np.array([-d[1], d[0]])
        bulge = 1 if left @ np.array([0.0, side]) > 0 else -1
        pts, _ = along_curve(arc_curve(pa, pb, float(m + 1), bulge), m)
    for nt, p in zip(run, pts):
        k.local[nt] = (float(p[0]), float(p[1]))
    return run


def layout_stack_local(
    mol: Structure, stems: list[Stem], k: Stack, in_helix: set[int]
) -> None:
    """Ladder coordinates (t along the stack, s across it) for every nucleotide.

    Hairpin loops and the strands of internal loops between stacked stems are
    part of the rigid ladder: hairpins as circles, internal-loop strands inline
    when they fit the gap and as an outward bulge when they do not.
    """
    t, hairpins, strands = _ladder_rows(mol, stems, k, in_helix)
    k.length = t
    # centre the stack on t = 0
    for key, (tt, ss) in list(k.local.items()):
        k.local[key] = (tt - t / 2, ss)
    placed_loops = []
    for sid, loop, ci, cj, direction in hairpins:
        ci = (ci[0] - t / 2, ci[1])
        cj = (cj[0] - t / 2, cj[1])
        _place_hairpin(k, loop, ci, cj, direction)
        placed_loops.append((sid, loop))
    for a, b in strands:
        run = _place_strand(k, a, b)
        if run is not None and len(run) >= 3:
            placed_loops.append((None, run))
    k.loops = placed_loops
