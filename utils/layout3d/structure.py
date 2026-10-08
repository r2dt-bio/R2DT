"""Nucleotides, base pairs and base stacking read from a 3D structure.

Coordinates come from the mmCIF (or PDB) file via gemmi.  Base pairs
(Leontis-Westhof classes) come from an FR3D ``*_basepair.txt`` or an RNApolis
``annotator -j`` JSON.  Base stacking comes from the annotation when it has
it (RNApolis JSON, FR3D ``*_stacking.txt``); otherwise it is detected from the
coordinates.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial import cKDTree

PURINE = ("N9", "C8", "N7", "C5", "C6", "N1", "C2", "N3", "C4")
PYRIMIDINE = ("N1", "C2", "N3", "C4", "C5", "C6")
CANONICAL = {"AU", "UA", "GC", "CG", "GU", "UG"}

Key = tuple[str, int, str]  # (auth chain, auth number, insertion code)


@dataclass
class Res:
    """One nucleotide: its place in the structure and its atom coordinates."""

    idx: int
    chain: str
    num: int
    icode: str
    name: str
    one: str
    atoms: dict

    @property
    def c1(self) -> np.ndarray:
        """Position of the C1' atom."""
        return self.atoms["C1'"]


def base_plane(res: Res) -> tuple[np.ndarray, np.ndarray] | None:
    """Centre and unit normal of the base ring, or None without enough ring atoms."""
    names = PURINE if "N9" in res.atoms else PYRIMIDINE
    pts = np.array([res.atoms[a] for a in names if a in res.atoms])
    if len(pts) < 4:
        return None
    centre = pts.mean(0)
    return centre, np.linalg.svd(pts - centre)[2][2]


def ring_normal(res: Res) -> np.ndarray | None:
    """Unit normal of the base ring (sign arbitrary)."""
    plane = base_plane(res)
    return None if plane is None else plane[1]


def canonical_letters(path: str) -> dict[Key, str]:
    """(auth chain, auth number, insertion code) -> parent one-letter code.

    Taken from the entity's canonical sequence, so modified nucleotides
    (PSU, 5MC, YYG...) get their parent letter.  Empty for files that are not
    mmCIF.
    """
    try:
        block = gemmi.cif.read(str(path)).sole_block()
    except (RuntimeError, ValueError):
        return {}
    can = {}
    for row in block.find(
        "_entity_poly.", ["entity_id", "pdbx_seq_one_letter_code_can"]
    ):
        can[row.str(0)] = "".join(row.str(1).split())
    out = {}
    scheme = block.find(
        "_pdbx_poly_seq_scheme.",
        ["entity_id", "seq_id", "pdb_strand_id", "auth_seq_num", "pdb_ins_code"],
    )
    for row in scheme:
        seq = can.get(row.str(0), "")
        try:
            pos = int(row.str(1))
        except ValueError:
            continue
        if not row.str(3) or row.str(3) in ("?", "."):
            continue
        try:
            num = int(row.str(3))
        except ValueError:
            continue
        icode = row.str(4) if row.str(4) not in ("?", ".") else ""
        if 0 < pos <= len(seq):
            out[(row.str(2), num, icode.strip())] = seq[pos - 1].upper()
    return out


def geometric_stackings(residues: list[Res]) -> set[frozenset]:
    """Base-base stacking from coordinates.

    Two bases stack when their rings are nearly parallel (within 35 deg),
    2.7-4.3 A apart along the mean normal, and offset by at most 3 A.
    """
    cent, norm, idx = [], [], []
    for res in residues:
        plane = base_plane(res)
        if plane is None:
            continue
        cent.append(plane[0])
        norm.append(plane[1])
        idx.append(res.idx)
    out: set[frozenset] = set()
    if len(cent) < 2:
        return out
    cent, norm = np.array(cent), np.array(norm)
    for a, b in cKDTree(cent).query_pairs(5.5):
        cos = abs(float(norm[a] @ norm[b]))
        if cos < math.cos(math.radians(35)):
            continue
        n = norm[a] + (norm[b] if norm[a] @ norm[b] >= 0 else -norm[b])
        n /= np.linalg.norm(n)
        d = cent[b] - cent[a]
        rise = abs(float(d @ n))
        offset = math.sqrt(max(float(d @ d) - rise * rise, 0.0))
        if 2.7 <= rise <= 4.3 and offset <= 3.0:
            out.add(frozenset((idx[a], idx[b])))
    return out


def _fr3d_units(path, key: dict[Key, int]):
    """(index, class, index) for every line of an FR3D annotation file.

    Units from models other than 1, or outside the kept residues, map to None.
    """
    with open(path) as handle:
        for raw in handle:
            parts = raw.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            ends = []
            for unit in (parts[0], parts[2]):
                u = unit.split("|")
                if len(u) < 5 or u[1] != "1":
                    ends.append(None)
                    continue
                icode = u[7] if len(u) > 7 else ""
                try:
                    ends.append(key.get((u[2], int(u[4]), icode.strip())))
                except ValueError:
                    ends.append(None)
            yield ends[0], parts[1], ends[1]


def read_fr3d_stackings(path, key: dict[Key, int]) -> set[frozenset]:
    """Base-base stacking (s33, s35, s53, s55) from an FR3D ``*_stacking.txt``.

    "Near" stackings (ns35 and friends) are left out.
    """
    out: set[frozenset] = set()
    for i, kind, j in _fr3d_units(path, key):
        if i is None or j is None or i == j or not kind.startswith("s"):
            continue
        out.add(frozenset((i, j)))
    return out


class Structure:  # pylint: disable=too-many-instance-attributes
    """Nucleotides with coordinates, base pairs (Leontis-Westhof) and stackings.

    ``annotation`` is an RNApolis JSON (``annotator -j``) or an FR3D
    ``*_basepair.txt``.  With FR3D, stacking is read from ``stacking`` (an FR3D
    ``*_stacking.txt``) when given, and detected from the coordinates otherwise.

    ``next[i]``/``prev[i]`` are the neighbouring nucleotides in the same chain
    and ``bonded[i]`` tells whether ``i -> next[i]`` is a covalent step.
    """

    def __init__(
        self,
        path,
        annotation,
        chains: set[str] | None = None,
        stacking=None,
    ):
        st = gemmi.read_structure(str(path))
        st.remove_alternative_conformations()
        st.remove_hydrogens()
        self.pairs: list[tuple[int, int, str]] = []
        self._seen_pairs: set[tuple[int, int]] = set()
        if str(annotation).endswith(".txt"):
            self.res = _fr3d_residues(path, st, chains)
            self._index()
            for i, lw, j in _fr3d_units(annotation, self.key):
                if (
                    len(lw) != 3 or lw[0] not in "ct"
                ):  # skip near ("ncWW") and odd classes
                    continue
                self._add_pair(i, j, lw)
            if stacking is not None:
                self.stackings = read_fr3d_stackings(stacking, self.key)
            else:
                self.stackings = geometric_stackings(self.res)
        else:
            with open(annotation) as handle:
                data = json.load(handle)
            self.res = _rnapolis_residues(st, data, chains)
            self._index()
            self._rnapolis_interactions(data)
        self.chains = list(dict.fromkeys(r.chain for r in self.res))

    def _index(self):
        self.key = {(r.chain, r.num, r.icode): r.idx for r in self.res}
        n = len(self.res)
        self.next: list[int | None] = [None] * n
        self.prev: list[int | None] = [None] * n
        self.bonded = [False] * n  # bonded[i]: i -> next[i] is a covalent step
        for a, b in zip(self.res, self.res[1:]):
            if a.chain != b.chain:
                continue
            self.next[a.idx], self.prev[b.idx] = b.idx, a.idx
            if "O3'" in a.atoms and "P" in b.atoms:
                gap = np.linalg.norm(a.atoms["O3'"] - b.atoms["P"])
                self.bonded[a.idx] = bool(gap < 2.6)
            else:
                self.bonded[a.idx] = b.num - a.num == 1

    def _add_pair(self, i, j, lw):
        if i is None or j is None or i == j or len(lw) != 3:
            return
        if i > j:  # the edge letters follow the nucleotides
            i, j, lw = j, i, lw[0] + lw[2] + lw[1]
        if (i, j) in self._seen_pairs:
            return
        self._seen_pairs.add((i, j))
        self.pairs.append((i, j, lw))

    def _rnapolis_interactions(self, data: dict):
        def idx_of(nt):
            auth = nt["auth"]
            key = (auth["chain"], auth["number"], (auth.get("icode") or "").strip())
            return self.key.get(key)

        for bp in data["base_pairs"]:
            self._add_pair(idx_of(bp["nt1"]), idx_of(bp["nt2"]), bp["lw"])
        self.stackings = set()
        for s in data["stackings"]:
            i, j = idx_of(s["nt1"]), idx_of(s["nt2"])
            if i is not None and j is not None:
                self.stackings.add(frozenset((i, j)))

    def seq_gap(self, a: int, b: int) -> int | None:
        """Nucleotides strictly between a and b when b follows a in the same chain."""
        if self.res[a].chain != self.res[b].chain or b <= a:
            return None
        return b - a - 1


def _atoms(residue) -> dict:
    return {x.name: np.array(x.pos.tolist()) for x in residue}


def _rnapolis_residues(st, data: dict, chains) -> list[Res]:
    """Residues and parent letters from the annotation, coordinates from gemmi."""
    letters = {e["index_"]: e["sequence"] for e in data["bpseq"]["entries"]}
    atoms_of = {}
    for ch in st[0]:
        for r in ch:
            atoms_of[(ch.name, r.seqid.num, r.seqid.icode.strip())] = r
    res: list[Res] = []
    for index, nt in sorted(data["bpseq_index"].items(), key=lambda kv: int(kv[0])):
        auth = nt["auth"]
        if chains and auth["chain"] not in chains:
            continue
        key = (auth["chain"], auth["number"], (auth.get("icode") or "").strip())
        residue = atoms_of.get(key)
        if residue is None:
            continue
        atoms = _atoms(residue)
        if "C1'" not in atoms:
            continue
        one = letters.get(int(index), "N").upper()
        res.append(Res(len(res), key[0], key[1], key[2], residue.name, one, atoms))
    return res


def _fr3d_residues(path, st, chains) -> list[Res]:
    """Nucleotides of the kept chains, with parent letters from the entity sequence."""
    letters = canonical_letters(path)
    res: list[Res] = []
    for ch in st[0]:
        if chains and ch.name not in chains:
            continue
        for r in ch:
            info = gemmi.find_tabulated_residue(r.name)
            atoms = _atoms(r)
            if "C1'" not in atoms or ("N1" not in atoms and "N9" not in atoms):
                continue
            key = (ch.name, r.seqid.num, r.seqid.icode.strip())
            one = letters.get(key)
            if not one or one not in "ACGUTN":
                one = "N"
                if info and info.one_letter_code.strip():
                    one = info.one_letter_code.strip().upper()
                one = one if one in "ACGUT" else "N"
            if one == "T":
                one = "U"
            res.append(Res(len(res), key[0], key[1], key[2], r.name, one, atoms))
    return res


def sibling_stacking_file(basepair_file) -> Path | None:
    """The FR3D ``*_stacking.txt`` written next to a ``*_basepair.txt``, if any."""
    path = Path(basepair_file)
    if not path.name.endswith("_basepair.txt"):
        return None
    sibling = path.with_name(path.name[: -len("_basepair.txt")] + "_stacking.txt")
    return sibling if sibling.exists() else None
