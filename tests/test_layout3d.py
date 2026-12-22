"""Tests for the 3D-anchored layouts (``utils/layout3d``, ``r2dt.py layout3d``).

Unit tests cover the geometry (arcs, the crossing index, the angle grid,
superposition), the annotation readers, Leontis-Westhof symbol orientation,
stacking and coaxial-stack detection, symmetry detection, the metrics, the
view of the 3D structure a layout is drawn in and the layout as an alternative
2D layout of the viewers (``utils/viewer_layouts``).

Regression tests lay out the structures of ``tests/examples/layout3d``
(``manifest.tsv``; see its README) and hold them to the drawing rules -- no
overlapping nucleotides, no crossings, no more connectors than
``baseline.json`` -- to the 3D coaxial stacks drawn as one ladder, and to a
view that shows the 3D structure the way it is drawn.  Set
``R2DT_UPDATE_LAYOUT3D_BASELINE=1`` to rewrite the baseline instead (in
Docker, the reference environment).
"""

import gzip
import json
import math
import os
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import gemmi
import numpy as np
from click.testing import CliRunner

from utils import multichain, viewer_layouts
from utils.layout3d import geometry as geo
from utils.layout3d.cli import layout3d as layout3d_command
from utils.layout3d.constants import PAIR_WIDTH, SPACING_FLOOR
from utils.layout3d.evaluate import options as entry_options
from utils.layout3d.evaluate import read_manifest
from utils.layout3d.helices import (
    Stem,
    column_vetoes,
    kissing_duplexes,
    loop_radius,
    stacking_graph,
    stacking_path,
)
from utils.layout3d.metrics import angle_error, fit_view, neighbours_kept, view_axes
from utils.layout3d.pipeline import (
    LayoutOptions,
    build_model,
    compute_layout,
    projector_axes,
)
from utils.layout3d.render import lw_symbols, oriented_lw
from utils.layout3d.structure import (
    PYRIMIDINE,
    Res,
    Structure,
    geometric_stackings,
    read_fr3d_stackings,
)
from utils.layout3d.symmetry import detect_symmetry

EXAMPLES = Path(__file__).resolve().parent / "examples" / "layout3d"
BASELINE = EXAMPLES / "baseline.json"
RESULTS = Path(__file__).resolve().parent / "results" / "layout3d"
TRNA = "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"

ENTRIES = {entry["id"]: entry for entry in read_manifest(EXAMPLES)}
# Tiny floating-point differences (another BLAS build) can flip a discrete
# choice of the relaxation, so layouts differ a little between machines: a
# connector more is tolerated (5% for large molecules).  Detection-level
# numbers (3D coaxial stacks, and which of them are joined in one ladder)
# depend on the 3D structure only and must match exactly.  The layout-level
# faithfulness numbers in the baseline are a record, not a test: they vary
# too much with such noise to judge one structure (see utils.layout3d.evaluate).
# The view of a layout does hold for one structure: seen along it, the 3D
# structure is turned against the drawing by a few degrees at most.
VIEW_TURN_SLACK = 15.0  # degrees
BASELINE_KEYS = (
    "nucleotides",
    "stacks",
    "connectors",
    "crossings",
    "min_spacing",
    "position_error",
    "angle_error",
    "neighbours_kept",
    "coaxial_3d",
    "coaxial_in_line",
    "coaxial_joined",
)


def arrow_slack(baseline: int) -> int:
    """Connectors allowed above the baseline, for cross-machine noise."""
    return max(1, round(0.05 * baseline))


def load(pdb: str, chains=None, annotation="fr3d", stacking=True) -> Structure:
    """A fixture structure with FR3D (or RNApolis) annotation."""
    ann = EXAMPLES / (
        f"{pdb}_basepair.txt" if annotation == "fr3d" else f"{pdb}_rnapolis.json"
    )
    stk = EXAMPLES / f"{pdb}_stacking.txt" if stacking else None
    return Structure(
        EXAMPLES / f"{pdb}.cif.gz", ann, set(chains) if chains else None, stk
    )


def options(pdb: str) -> LayoutOptions:
    """Layout options of a regression entry (from the manifest)."""
    return entry_options(ENTRIES[pdb])


def ring(centre, normal, radius=1.4):
    """Pyrimidine-like ring atoms in the plane through ``centre`` normal to ``normal``."""
    normal = np.asarray(normal, float) / np.linalg.norm(normal)
    e1 = np.cross(normal, [1.0, 0, 0] if abs(normal[0]) < 0.9 else [0, 1.0, 0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    atoms = {}
    for q, name in enumerate(PYRIMIDINE):
        a = 2 * math.pi * q / len(PYRIMIDINE)
        atoms[name] = np.asarray(centre, float) + radius * (
            math.cos(a) * e1 + math.sin(a) * e2
        )
    atoms["C1'"] = atoms["N1"] + 1.5 * e1
    return atoms


class TestLayout3dGeometry(unittest.TestCase):
    """Rotations, the angle grid, arcs and crossing tests."""

    def test_rotation_and_angle_grid(self):
        """rot turns counter-clockwise; snap prefers 90-degree steps, upright takes only those."""
        np.testing.assert_allclose(
            geo.rot(math.pi / 2) @ [1.0, 0.0], [0.0, 1.0], atol=1e-12
        )
        self.assertEqual(geo.snap(math.radians(25)), 0.0)
        self.assertAlmostEqual(geo.snap(math.radians(35)), math.pi / 4)
        self.assertAlmostEqual(geo.snap(math.radians(100)), math.pi / 2)
        self.assertAlmostEqual(geo.snap(math.radians(-170)), math.pi)
        self.assertEqual(geo.upright(math.radians(40)), 0.0)
        self.assertAlmostEqual(geo.upright(math.radians(50)), math.pi / 2)
        self.assertAlmostEqual(abs(geo.upright(math.radians(-170))), math.pi)

    def test_arc_has_length_and_side(self):
        """An arc joins its ends, has the requested length and bulges to the given side."""
        a, b = np.array([0.0, 0.0]), np.array([4.0, 0.0])
        for side in (1, -1):
            curve = geo.arc_curve(a, b, 6.0, side)
            np.testing.assert_allclose(curve[0], a, atol=1e-9)
            np.testing.assert_allclose(curve[-1], b, atol=1e-9)
            length = np.linalg.norm(np.diff(curve, axis=0), axis=1).sum()
            self.assertAlmostEqual(length, 6.0, delta=0.01)
            self.assertGreater(curve[len(curve) // 2][1] * side, 1.0)
            self.assertEqual(geo.self_crossings(curve), 0)
        straight = geo.arc_curve(a, b, 3.0, 1)  # shorter than the chord
        np.testing.assert_allclose(straight[:, 1], 0.0)

    def test_points_along_a_curve_are_evenly_spaced(self):
        """along_curve returns m interior points at equal arc length."""
        line = np.stack([np.linspace(0, 10, 101), np.zeros(101)], 1)
        pts, length = geo.along_curve(line, 4)
        self.assertAlmostEqual(length, 10.0)
        np.testing.assert_allclose(pts[:, 0], [2.0, 4.0, 6.0, 8.0])

    def test_kabsch_and_signed_angle(self):
        """Superposition recovers a rotation; signed_angle reads its angle about the axis."""
        rng = np.random.default_rng(1)
        src = rng.normal(size=(12, 3))
        angle = math.radians(72)
        rmat = np.array(
            [
                [math.cos(angle), -math.sin(angle), 0],
                [math.sin(angle), math.cos(angle), 0],
                [0, 0, 1],
            ]
        )
        dst = src @ rmat.T + [1.0, -2.0, 0.5]
        found, shift = geo.kabsch(src, dst)
        np.testing.assert_allclose(found, rmat, atol=1e-9)
        np.testing.assert_allclose(shift, [1.0, -2.0, 0.5], atol=1e-9)
        self.assertAlmostEqual(geo.signed_angle(found, np.array([0, 0, 1.0])), angle)

    def test_crossing_index_matches_brute_force(self):
        """The grid index finds exactly the crossings a brute-force test finds."""
        rng = np.random.default_rng(7)
        starts = rng.uniform(0, 30, size=(300, 2))
        segs = [(p, p + rng.normal(scale=3.0, size=2)) for p in starts]
        brute = set()
        for i, (a, b) in enumerate(segs):
            for j in range(i + 1, len(segs)):
                c, d = segs[j]
                if geo.cross_mask(a[None], (b - a)[None], c[None], (d - c)[None])[0]:
                    brute.add((i, j))
        index = geo.SegmentIndex(segs)
        self.assertEqual({tuple(map(int, p)) for p in index.pairs()}, brute)
        self.assertEqual(geo.count_crossings(segs), len(brute))
        self.assertGreater(len(brute), 0)
        many = segs + segs[:150]  # > 400 segments: indexed path of crossings_between
        cand = segs[:10]
        self.assertEqual(
            geo.crossings_between(cand, many),
            sum(
                int(geo.cross_mask(a[None], (b - a)[None], c[None], (d - c)[None])[0])
                for a, b in cand
                for c, d in many
            ),
        )

    def test_touching_segments_do_not_cross(self):
        """Segments sharing an endpoint, or parallel, are not crossings."""
        a, b, c = np.array([0.0, 0]), np.array([2.0, 0]), np.array([2.0, 2])
        self.assertEqual(geo.crossings_between([(a, b)], [(b, c)]), 0)
        self.assertEqual(geo.crossings_between([(a, b)], [(a + [0, 1], b + [0, 1])]), 0)
        self.assertEqual(geo.crossings_between([(a, c)], [(b, np.array([0.0, 2]))]), 1)

    def test_hull_of_collinear_points_is_one_edge(self):
        """hull_edges falls back to the extreme points for a straight ladder."""
        pts = np.stack([np.arange(5.0), np.zeros(5)], 1)
        edges = geo.hull_edges(pts)
        self.assertEqual(len(edges), 1)
        self.assertEqual(sorted(float(p[0]) for p in edges[0]), [0.0, 4.0])
        self.assertEqual(
            len(geo.hull_edges(np.array([[0, 0], [1, 0], [1, 1], [0, 1.0]]))), 4
        )

    def test_hairpin_loop_circle_closes(self):
        """loop_radius: m unit chords plus the closing pair go once round the circle."""
        for m in (3, 4, 7, 12):
            r = loop_radius(m)
            turn = (m + 1) * 2 * math.asin(0.5 / r) + 2 * math.asin(PAIR_WIDTH / 2 / r)
            self.assertAlmostEqual(turn, 2 * math.pi, places=6)


class TestLayout3dAnnotation(unittest.TestCase):
    """Structure readers and the orientation of Leontis-Westhof classes."""

    def test_both_readers_give_parent_letters(self):
        """FR3D and RNApolis inputs agree; modified nucleotides get their parent letter."""
        fr3d = load("1EHZ", "A")
        rnapolis = load("1EHZ", "A", annotation="rnapolis")
        self.assertEqual("".join(r.one for r in fr3d.res), TRNA)
        self.assertEqual("".join(r.one for r in rnapolis.res), TRNA)
        self.assertIn("PSU", {r.name for r in fr3d.res})
        self.assertGreater(len(fr3d.pairs), 20)
        self.assertGreater(len(rnapolis.stackings), 20)

    def test_pair_edges_follow_the_nucleotides(self):
        """A pair listed in reverse is stored low-high with its edge letters swapped."""
        mol = load("1EHZ", "A")
        num = {r.idx: r.num for r in mol.res}
        lw = {(num[i], num[j]): c for i, j, c in mol.pairs}
        self.assertEqual(lw[(8, 14)], "tWH")  # U8 Watson-Crick edge, A14 Hoogsteen
        self.assertTrue(all(i < j for i, j, _ in mol.pairs))
        with tempfile.TemporaryDirectory() as tmp:
            reversed_file = Path(tmp) / "1EHZ_basepair.txt"
            reversed_file.write_text("1EHZ|1|A|A|14\ttHW\t1EHZ|1|A|U|8\t0\n")
            swapped = Structure(EXAMPLES / "1EHZ.cif.gz", reversed_file, {"A"})
        self.assertEqual(
            [(num[i], num[j], c) for i, j, c in swapped.pairs], [(8, 14, "tWH")]
        )

    def test_fr3d_stacking_reader(self):
        """Only true stackings (s33/s35/s53/s55) of model 1 are read."""
        mol = load("1EHZ", "A", stacking=False)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "x_stacking.txt"
            path.write_text(
                "1EHZ|1|A|G|1\ts35\t1EHZ|1|A|C|2\t0\n"
                "1EHZ|1|A|G|1\tns55\t1EHZ|1|A|A|73\t0\n"
                "1EHZ|2|A|G|1\ts35\t1EHZ|2|A|C|2\t0\n"
            )
            stacks = read_fr3d_stackings(path, mol.key)
        g1, c2 = mol.key[("A", 1, "")], mol.key[("A", 2, "")]
        self.assertEqual(stacks, {frozenset((g1, c2))})

    def test_lw_symbol_orientation_under_pair_swaps(self):
        """Each edge symbol sits at, and points to, its own nucleotide in either order."""
        lw_of = {(3, 9): "tHS"}
        self.assertEqual(oriented_lw(lw_of, 3, 9), "tHS")
        self.assertEqual(oriented_lw(lw_of, 9, 3), "tSH")
        self.assertEqual(oriented_lw(lw_of, 4, 5), "cWW")
        p3, p9 = np.array([0.0, 0.0]), np.array([2.0, 0.0])
        forward = lw_symbols(p3, p9, oriented_lw(lw_of, 3, 9), 0.4)
        backward = lw_symbols(p9, p3, oriented_lw(lw_of, 9, 3), 0.4)

        def by_edge(symbols):
            return {
                e: (tuple(np.round(c, 6)), round(math.cos(a), 6))
                for c, e, a, _ in symbols
            }

        self.assertEqual(by_edge(forward), by_edge(backward))
        centre_h, _, angle_h, cis = next(s for s in forward if s[1] == "H")
        self.assertLess(np.linalg.norm(centre_h - p3), np.linalg.norm(centre_h - p9))
        self.assertAlmostEqual(math.cos(angle_h), -1.0)  # points back at nucleotide 3
        self.assertFalse(cis)
        (single,) = lw_symbols(p3, p9, "cWW", 0.4)
        self.assertEqual(single[1], "W")
        self.assertTrue(single[3])
        np.testing.assert_allclose(single[0], [1.0, 0.0])


class TestLayout3dStacking(unittest.TestCase):
    """Base stacking and coaxial stacks of helices."""

    def test_short_loop_loop_kiss_is_not_a_helix(self):
        """A short duplex joining two hairpin loops is a kiss; a hairpin in one loop is not."""
        mol = SimpleNamespace(res=[SimpleNamespace(chain="A")] * 40)
        mol.seq_gap = lambda a, b: b - a - 1 if b > a else None
        hairpins = [Stem(0, [(0, 15), (1, 14), (2, 13)]), Stem(1, [(20, 35), (21, 34)])]
        kiss = Stem(2, [(6, 28), (7, 27)])
        self.assertEqual(kissing_duplexes(mol, hairpins + [kiss], 3), {2})
        self.assertEqual(kissing_duplexes(mol, hairpins + [kiss], 1), set())
        inner = Stem(3, [(4, 11), (5, 10)])
        self.assertEqual(kissing_duplexes(mol, hairpins + [inner], 3), set())

    def test_geometric_stacking(self):
        """Parallel rings 3.4 A apart stack; perpendicular or offset ones do not."""
        up = [0, 0, 1.0]
        res = [
            Res(0, "A", 1, "", "C", "C", ring([0, 0, 0], up)),
            Res(1, "A", 2, "", "C", "C", ring([0, 0, 3.4], up)),
            Res(2, "A", 3, "", "C", "C", ring([0, 0, -3.4], [1.0, 0, 0])),
            Res(3, "A", 4, "", "C", "C", ring([4.0, 0, 3.4], up)),
        ]
        self.assertEqual(geometric_stackings(res), {frozenset((0, 1))})

    def test_stacking_columns(self):
        """Column length counts stacking contacts through non-helix nucleotides only."""
        graph = stacking_graph({frozenset(p) for p in [(1, 2), (2, 3), (3, 4), (4, 5)]})
        helix = {1, 10, 5, 11}
        self.assertEqual(stacking_path(graph, (1, 10), (5, 11), helix, 4), 4)
        self.assertIsNone(stacking_path(graph, (1, 10), (5, 11), helix, 3))
        self.assertIsNone(stacking_path(graph, (1, 10), (5, 11), helix | {3}, 4))
        direct = stacking_graph({frozenset((10, 11))})
        self.assertEqual(stacking_path(direct, (1, 10), (5, 11), helix, 4), 1)

    def test_column_vetoed_by_a_direct_contact(self):
        """A column loses to a more direct contact of either end (kissing loops)."""
        self.assertEqual(column_vetoes({(0, 1): 1, (0, 2): 3}), {(0, 2)})
        self.assertEqual(column_vetoes({(0, 2): 3, (2, 5): 2}), {(0, 2)})
        self.assertEqual(column_vetoes({(0, 2): 3, (4, 5): 1}), set())

    def test_trna_l_shape(self):
        """tRNA: acceptor on T, anticodon on D."""
        model, _ = build_model(load("1EHZ", "A"), options("1EHZ"))
        stacks = sorted(
            "/".join(sorted(model.stems[s].name for s, _ in k.items))
            for k in model.stacks
        )
        self.assertEqual(stacks, ["AC/D", "T/acc"])

    def test_p6_stacks_on_p4(self):
        """Tetrahymena intron: P6 continues P4 across J4/6 (a stacked column)."""
        model, _ = build_model(load("7EZ0", "N"), options("7EZ0"))
        stack_of = {
            model.stems[s].name: k.kid for k in model.stacks for s, _ in k.items
        }
        self.assertEqual(stack_of["P6"], stack_of["P4"])
        self.assertEqual(stack_of["P5"], stack_of["P4"])
        self.assertEqual(stack_of["P6b"], stack_of["P6"])


class TestLayout3dSymmetry(unittest.TestCase):
    """Cn assemblies of identical chains."""

    def test_synthetic_c4(self):
        """Four copies rotated by 90 degrees about z form a C4 ring in rotation order."""
        rng = np.random.default_rng(3)
        base = rng.normal(size=(10, 3)) + [8.0, 0, 0]
        res, chains = [], "ABCD"
        for q, ch in enumerate(chains):
            a = q * math.pi / 2
            rmat = np.array(
                [
                    [math.cos(a), -math.sin(a), 0],
                    [math.sin(a), math.cos(a), 0],
                    [0, 0, 1],
                ]
            )
            for n, p in enumerate(base @ rmat.T):
                res.append(Res(len(res), ch, n + 1, "", "A", "A", {"C1'": p}))
        sym = detect_symmetry(SimpleNamespace(chains=list(chains), res=res))
        self.assertEqual(sym.n, 4)
        self.assertEqual(sym.label, "C4")
        self.assertAlmostEqual(abs(float(sym.axis @ [0, 0, 1.0])), 1.0, places=6)
        self.assertEqual(sym.tile["A"], 0)
        self.assertEqual(sym.tile["C"], 2)
        self.assertEqual({sym.tile["B"], sym.tile["D"]}, {1, 3})

    def test_prna_pentamer(self):
        """The phi29 pRNA ring is C5."""
        sym = detect_symmetry(load("6QYZ", stacking=False))
        self.assertEqual(sym.label, "C5")
        self.assertEqual(sorted(sym.tile.values()), [0, 1, 2, 3, 4])


class TestLayout3dMetrics(unittest.TestCase):
    """Faithfulness metrics on synthetic inputs."""

    def test_exact_projection_fits(self):
        """A similarity image of a projection (even mirrored) fits in position and angle.

        Its view is found too: the 3D directions drawn as +x and +y.  A
        mirrored drawing is the same structure seen from the other side.
        """
        rng = np.random.default_rng(5)
        x3 = rng.normal(scale=10, size=(9, 3))
        u3 = rng.normal(size=(9, 3))
        u3 /= np.linalg.norm(u3, axis=1)[:, None]
        view = np.array([0.3, -0.5, 0.8])
        view /= np.linalg.norm(view)
        e1 = np.cross(view, [1.0, 0, 0])
        e1 /= np.linalg.norm(e1)
        basis = np.stack([e1, np.cross(view, e1)])
        for turn in (geo.rot(0.7), np.diag([-1.0, 1.0]) @ geo.rot(0.7)):
            u2 = u3 @ basis.T @ turn
            frames = SimpleNamespace(
                c3=x3,
                c2=0.37 * x3 @ basis.T @ turn + [5.0, -3.0],
                u3=u3,
                u2=u2 / np.linalg.norm(u2, axis=1)[:, None],
                w=np.ones(9),
            )
            error, found, rmat, scale = fit_view(frames)
            self.assertLess(error, 1e-3)
            self.assertAlmostEqual(scale, 0.37, places=3)
            self.assertLess(angle_error(frames, found, rmat), 0.5)
            axes = view_axes(found, rmat)
            np.testing.assert_allclose(axes, (basis.T @ turn).T, atol=1e-3)
            side = float(np.cross(axes[0], axes[1]) @ view)
            self.assertAlmostEqual(side, np.linalg.det(turn), places=3)
        frames.c2 = rng.normal(size=(9, 2))
        self.assertGreater(fit_view(frames)[0], 0.3)

    def test_projector_axes(self):
        """The directions a projector draws as +x and +y, whatever its scale and shift."""
        plane = np.array([[0.0, 0.6, 0.8], [1.0, 0.0, 0.0]])

        def projector(x):
            return 3.0 * geo.rot(0.4) @ (plane @ x) + [2.0, -1.0]

        np.testing.assert_allclose(
            projector_axes(projector), geo.rot(0.4) @ plane, atol=1e-9
        )

    def test_neighbours_kept(self):
        """A flat layout keeps every neighbour; a scrambled one does not."""
        c3 = np.array([[0, 0, 0], [1, 0, 0], [5, 0, 0], [6, 0, 0], [20, 0, 0.0]])
        frames = SimpleNamespace(c3=c3, c2=c3[:, :2], w=np.ones(5))
        self.assertEqual(neighbours_kept(frames), 1.0)
        scrambled = SimpleNamespace(c3=c3, c2=c3[[4, 2, 1, 0, 3], :2], w=np.ones(5))
        self.assertLess(neighbours_kept(scrambled), 1.0)


class TestLayout3dCommand(unittest.TestCase):
    """``r2dt.py layout3d`` end to end on tRNA."""

    def test_command_writes_reproducible_outputs(self):
        """Diagram, thumbnail and JSON are written, and the SVG is byte-reproducible."""
        args = [
            str(EXAMPLES / "1EHZ.cif.gz"),
            None,
            "--chains",
            "A",
            "--basepairs",
            str(EXAMPLES / "1EHZ_basepair.txt"),
            "--names",
            str(EXAMPLES / "names_trna.txt"),
            "-q",
        ]
        svgs = []
        with tempfile.TemporaryDirectory() as tmp:
            for run in ("a", "b"):
                args[1] = str(Path(tmp) / run)
                result = CliRunner().invoke(layout3d_command, args)
                self.assertEqual(result.exit_code, 0, result.output)
                out = Path(args[1])
                for name in ("1EHZ_A.svg", "1EHZ_A.thumb.svg", "1EHZ_A.json"):
                    self.assertTrue((out / name).exists(), name)
                svgs.append((out / "1EHZ_A.svg").read_bytes())
            layout = json.loads((out / "1EHZ_A.json").read_text())
        self.assertEqual(svgs[0], svgs[1])
        self.assertIn(b">acc<", svgs[0])
        self.assertEqual(len(layout["nucleotides"]), 76)
        self.assertEqual(layout["metrics"]["coaxial_in_line"], 1.0)
        self.assertEqual(sorted(layout["view"]), ["right", "up"])
        for axis in layout["view"].values():
            self.assertAlmostEqual(math.hypot(*axis), 1.0, places=4)


class TestLayout3dViewer(unittest.TestCase):
    """The layout as an alternative 2D layout of the 2D+3D viewers."""

    @staticmethod
    def strand(count, chain="A", start=0.0, connectors=()):
        """A layout3d JSON of one straight strand, one unit per nucleotide."""
        return {
            "nucleotides": [
                {"chain": chain, "num": q + 1, "icode": "", "x": start + q, "y": 0.0}
                for q in range(count)
            ],
            "connectors": [list(step) for step in connectors],
            "metrics": {"connectors": len(connectors)},
        }

    @staticmethod
    def centres(variant):
        """Nucleotide centres of a variant in layout units, in label order."""
        points = []
        for path in variant["svg_paths"][2:]:
            numbers = [float(x) for x in path.replace("M", ",").split(",") if x]
            points.append(
                (
                    numbers[2] / viewer_layouts.UNIT_PX,
                    numbers[3] / viewer_layouts.UNIT_PX,
                )
            )
        return points

    def assert_no_overlaps(self, points):
        """No two nucleotide centres closer than the layout's spacing floor."""
        closest = min(
            math.dist(a, b) for i, a in enumerate(points) for b in points[i + 1 :]
        )
        self.assertGreaterEqual(closest, 0.9)

    def test_arc_has_unit_steps_on_the_asked_side(self):
        """A gap too short for a straight line becomes an arc of unit steps."""
        for side in (1, -1):
            arc = viewer_layouts.arc_between((0.0, 0.0), (2.0, 0.0), 5, side)
            self.assertEqual(len(arc), 5)
            steps = [
                math.dist(a, b) for a, b in zip([(0.0, 0.0)] + arc, arc + [(2.0, 0.0)])
            ]
            for step in steps:
                self.assertAlmostEqual(step, 1.0, places=6)
            self.assertTrue(all(side * y > 0 for _, y in arc))
        line = viewer_layouts.arc_between((0.0, 0.0), (10.0, 0.0), 4, 1)
        self.assertEqual([round(x, 6) for x, _ in line], [2.0, 4.0, 6.0, 8.0])
        self.assertTrue(all(y == 0 for _, y in line))

    def test_unit_ids_give_residue_keys(self):
        """Unit ids are read as layout3d reads them, insertion codes included."""
        self.assertEqual(viewer_layouts.unit_key("1EHZ|1|A|G|10"), ("A", 10, ""))
        self.assertEqual(viewer_layouts.unit_key("4V9F|1|0|A|100|||B"), ("0", 100, "B"))
        self.assertIsNone(viewer_layouts.unit_key("1EHZ|1|A|G|x"))
        self.assertIsNone(viewer_layouts.unit_key(None))
        keys = viewer_layouts.single_chain_keys(
            {"X|1|A|G|5": 0, "X|1|A|C|7": 1}, [False, True, False, True], 4
        )
        self.assertEqual(keys, [None, ("A", 5, ""), None, ("A", 7, "")])

    def test_labels_keep_the_layout(self):
        """With every label in the layout, the drawing is the layout itself."""
        layout = self.strand(6)
        variant = viewer_layouts.layout3d_variant(
            layout, [("A", q + 1, "") for q in range(6)]
        )
        points = self.centres(variant)
        self.assertEqual(len(variant["svg_paths"]), 6 + 2)
        for a, b in zip(points, points[1:]):
            self.assertAlmostEqual(math.dist(a, b), 1.0, places=6)
        self.assertEqual(variant["dimensions"]["width"], (5 + 4) * 25.0)
        self.assertEqual(variant["connectors"], [])
        self.assertEqual(variant["backbone_breaks"], [])
        self.assertEqual(variant["_layout"]["filled"], 0)

    def test_unresolved_labels_are_drawn_between_their_neighbours(self):
        """Labels without coordinates get a place of their own, without overlaps."""
        layout = self.strand(8)
        placed = [("A", q + 1, "") for q in range(8)]
        keys = [None] * 3 + placed[:4] + [None] * 6 + placed[4:] + [None] * 2
        variant = viewer_layouts.layout3d_variant(layout, keys)
        points = self.centres(variant)
        self.assertEqual(len(points), len(keys))
        self.assertEqual(variant["_layout"]["placed"], 8)
        self.assertEqual(variant["_layout"]["filled"], 11)
        self.assert_no_overlaps(points)
        # the six unresolved residues bulge out between labels 7 and 14
        gap = points[6:14]
        self.assertTrue(all(math.dist(a, b) < 1.5 for a, b in zip(gap, gap[1:])))
        self.assertTrue(all(abs(y - gap[0][1]) > 0.5 for _, y in gap[1:-1]))

    def test_connectors_and_chain_ends(self):
        """Connectors follow the labels; the backbone stops at a chain end."""
        layout = self.strand(5, connectors=[(1, 2), (3, 4)])
        other = self.strand(4, chain="B", start=20.0)
        layout["nucleotides"] += other["nucleotides"]
        keys = [("A", q + 1, "") for q in range(5)] + [
            ("B", q + 1, "") for q in range(4)
        ]
        # an unresolved residue between A4 and A5 takes the place of that connector
        keys.insert(4, None)
        chains = ["A"] * 6 + ["B"] * 4
        variant = viewer_layouts.layout3d_variant(layout, keys, chains)
        self.assertEqual(variant["connectors"], [[2, 3]])
        self.assertEqual(variant["backbone_breaks"], [6])
        self.assert_no_overlaps(self.centres(variant))

    def test_another_numbering_is_not_drawn(self):
        """A layout of other residues, or none at all, gives no variant."""
        layout = self.strand(6)
        self.assertIsNone(
            viewer_layouts.layout3d_variant(layout, [("Z", q, "") for q in range(6)])
        )
        self.assertIsNone(viewer_layouts.layout3d_variant(None, [("A", 1, "")]))
        self.assertIsNone(
            viewer_layouts.layout3d_variant(
                layout, [("A", 1, ""), ("B", 1, "")], ["A", "B"]
            )
        )

    def test_view_reaches_the_viewer(self):
        """The view of the layout is handed to the viewer with the coordinates."""
        keys = [("A", q + 1, "") for q in range(6)]
        layout = self.strand(6)
        variant = viewer_layouts.layout3d_variant(layout, keys)
        self.assertIsNone(variant["_layout"]["view"])
        layout["view"] = {"right": [1.0, 0.0, 0.0], "up": [0.0, 0.0, 1.0]}
        variant = viewer_layouts.layout3d_variant(layout, keys)
        self.assertEqual(variant["_layout"]["view"], layout["view"])

        # shown = model @ rotation: a quarter turn that takes x to y
        quarter = [[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]
        turned = viewer_layouts.turn_view(layout, quarter)
        self.assertEqual(turned["view"]["right"], [0.0, 1.0, 0.0])
        self.assertEqual(turned["view"]["up"], [0.0, 0.0, 1.0])
        self.assertEqual(turned["nucleotides"], layout["nucleotides"])
        self.assertIs(viewer_layouts.turn_view(layout, None), layout)
        self.assertIsNone(viewer_layouts.turn_view(None, quarter))
        self.assertNotIn("view", viewer_layouts.turn_view(self.strand(2), quarter))

    def test_view_turns_with_a_superposed_model(self):
        """A view in a model's own frame, turned as the model is onto the reference."""
        angle = math.radians(70)
        spin = np.array(
            [
                [math.cos(angle), math.sin(angle), 0.0],
                [-math.sin(angle), math.cos(angle), 0.0],
                [0.0, 0.0, 1.0],
            ]
        ) @ np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]])
        index = [("A", number) for number in range(1, 77)]
        with tempfile.TemporaryDirectory() as tmp:
            ref, model = Path(tmp) / "ref.cif", Path(tmp) / "model.cif"
            ref.write_bytes(gzip.decompress((EXAMPLES / "1EHZ.cif.gz").read_bytes()))
            moved = gemmi.read_structure(str(ref))
            moved.setup_entities()
            for atom in (a for c in moved[0] for r in c for a in r):
                atom.pos = gemmi.Position(
                    *(np.array(atom.pos.tolist()) @ spin + [30.0, -12.0, 55.0])
                )
            moved.make_mmcif_document().write_file(str(model))
            rmsd, used, rotation = multichain.superpose_model_onto_reference(
                str(ref),
                str(model),
                index,
                index,
                str(Path(tmp) / "aligned.cif"),
                quiet=True,
            )
        self.assertLess(rmsd, 0.01)
        self.assertEqual(used, 62)  # the modified nucleotides are left out
        # model = reference @ spin, so a direction of the model file is that
        # direction @ spin.T where the model is shown: here its x and z axes.
        own = {"view": {"right": [1.0, 0.0, 0.0], "up": [0.0, 0.0, 1.0]}}
        shown = viewer_layouts.turn_view(own, rotation)["view"]
        np.testing.assert_allclose(shown["right"], spin.T[0], atol=1e-3)
        np.testing.assert_allclose(shown["up"], spin.T[2], atol=1e-3)

    def test_variant_file_follows_the_layout(self):
        """The coordinates file is written, and removed when there is no layout."""
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            self.assertTrue(viewer_layouts.set_variant(folder, {"svg_paths": []}))
            self.assertTrue((folder / "api.3d.json").is_file())
            self.assertFalse(viewer_layouts.set_variant(folder, None))
            self.assertFalse((folder / "api.3d.json").exists())
        self.assertEqual(viewer_layouts.layout_file("auto"), "api.json")
        self.assertEqual(
            viewer_layouts.layout_entry(
                "auto", viewer_layouts.default_layout_label("E_Phe")
            ),
            {"id": "auto", "label": "R2DT template (E_Phe)", "file": "api.json"},
        )
        self.assertEqual(viewer_layouts.default_layout_label(), "Template-free")

    def test_trna_in_the_viewer_numbering(self):
        """tRNA laid out by the command, then mapped onto a viewer's labels."""
        basepairs = EXAMPLES / "1EHZ_basepair.txt"
        with tempfile.TemporaryDirectory() as tmp:
            layout = viewer_layouts.run_layout3d(
                EXAMPLES / "1EHZ.cif.gz", basepairs, tmp, "1EHZ", ["A"], quiet=True
            )
            self.assertTrue((Path(tmp) / "1EHZ.svg").is_file())
            skipped = viewer_layouts.run_layout3d(
                EXAMPLES / "1EHZ.cif.gz",
                basepairs,
                Path(tmp) / "big",
                "1EHZ",
                ["A"],
                n_nt=viewer_layouts.LAYOUT3D_MAX_NT + 1,
                quiet=True,
            )
            missing = viewer_layouts.run_layout3d(
                EXAMPLES / "1EHZ.cif.gz",
                Path(tmp) / "none_basepair.txt",
                Path(tmp) / "none",
                "1EHZ",
                quiet=True,
            )
        self.assertIsNone(skipped)
        self.assertIsNone(missing)
        self.assertEqual(len(layout["nucleotides"]), 76)
        # the viewer shows a sequence with two unresolved residues at each end
        keys = [(n["chain"], n["num"], n["icode"]) for n in layout["nucleotides"]]
        variant = viewer_layouts.layout3d_variant(
            layout, [None] * 2 + keys + [None] * 2
        )
        self.assertEqual(variant["_layout"]["placed"], 76)
        self.assertEqual(len(variant["svg_paths"]), 80 + 2)
        self.assertEqual(len(variant["connectors"]), layout["metrics"]["connectors"])
        self.assert_no_overlaps(self.centres(variant))


class TestLayout3dRegression(unittest.TestCase):
    """Drawing rules on a fixed set of structures, against ``baseline.json``."""

    update = os.environ.get("R2DT_UPDATE_LAYOUT3D_BASELINE", "0") == "1"
    keep = os.environ.get("R2DT_KEEP_TEST_RESULTS", "0") == "1"

    @classmethod
    def setUpClass(cls):
        cls.baseline = json.loads(BASELINE.read_text()) if BASELINE.exists() else {}

    @classmethod
    def tearDownClass(cls):
        if cls.update:
            BASELINE.write_text(
                json.dumps(cls.baseline, indent=2, sort_keys=True) + "\n"
            )

    def check(self, pdb: str):
        """Lay out one entry and hold it to the drawing rules and the baseline."""
        result = compute_layout(
            EXAMPLES / f"{pdb}.cif.gz", EXAMPLES / f"{pdb}_basepair.txt", options(pdb)
        )
        m = result.metrics
        if self.keep:
            from utils.layout3d.pipeline import (  # pylint: disable=import-outside-toplevel
                write_outputs,
            )

            RESULTS.mkdir(parents=True, exist_ok=True)
            write_outputs(
                result,
                svg=RESULTS / f"{pdb}.svg",
                json_path=RESULTS / f"{pdb}.json",
                title=pdb,
            )
        if self.update:
            self.baseline[pdb] = {key: m[key] for key in BASELINE_KEYS}
            return
        base = self.baseline[pdb]
        self.assertGreaterEqual(m["min_spacing"], SPACING_FLOOR, "nucleotides overlap")
        self.assertEqual(m["crossings"], 0, "backbone or rungs cross")
        self.assertLessEqual(
            m["connectors"],
            base["connectors"] + arrow_slack(base["connectors"]),
            "more connectors than the baseline",
        )
        self.assertEqual(
            m["coaxial_3d"], base["coaxial_3d"], "3D coaxial stacks changed"
        )
        self.assertGreaterEqual(
            m["coaxial_joined"],
            base["coaxial_joined"],
            "3D coaxial stacks no longer joined in one ladder",
        )
        if m["symmetry"]:  # a ring of tiles is not one view of the structure
            self.assertIsNone(result.view)
            return
        # Seen along the view, the C1' atoms lie as they are drawn: not turned
        # in the plane, and not as a mirror image.
        placed = [r for r in result.model.mol.res if r.idx in result.pos]
        seen = np.array([r.c1 for r in placed]) @ result.view.T
        drawn = np.array([result.pos[r.idx] for r in placed])
        cross = (seen - seen.mean(0)).T @ (drawn - drawn.mean(0))
        proper = complex(cross[0, 0] + cross[1, 1], cross[0, 1] - cross[1, 0])
        mirrored = complex(cross[0, 0] - cross[1, 1], cross[0, 1] + cross[1, 0])
        np.testing.assert_allclose(result.view @ result.view.T, np.eye(2), atol=1e-9)
        self.assertLess(
            abs(math.degrees(math.atan2(proper.imag, proper.real))),
            VIEW_TURN_SLACK,
            "the view is turned against the drawing",
        )
        self.assertGreater(abs(proper), abs(mirrored), "the view is from the back")

    def test_trna(self):
        """tRNA-Phe (1EHZ)."""
        self.check("1EHZ")

    def test_spinach(self):
        """Spinach aptamer (4KZD)."""
        self.check("4KZD")

    def test_p4_p6(self):
        """Tetrahymena P4-P6 domain (1GID)."""
        self.check("1GID")

    def test_prna_pentamer(self):
        """phi29 pRNA pentamer (6QYZ, C5 ring of tiles)."""
        self.check("6QYZ")

    def test_px_triangle(self):
        """Paranemic-crossover RNA triangle (8BTZ)."""
        self.check("8BTZ")

    def test_origami_tile(self):
        """RNA origami 3-helix tile (8TVZ)."""
        self.check("8TVZ")

    def test_group_i_intron(self):
        """Tetrahymena group I intron (7EZ0)."""
        self.check("7EZ0")


if __name__ == "__main__":
    unittest.main()
