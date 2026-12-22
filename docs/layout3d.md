# 3D-anchored layouts

The `layout3d` command draws an RNA 3D structure as a 2D diagram in which every
helix -- nested, pseudoknotted, kissing or intermolecular -- is a straight
ladder placed where it sits in 3D, coaxial stacks are drawn in line, and the
backbone is threaded between the ladders. Tree layouts do the opposite: they
keep the backbone continuous and give up on the helices, so pseudoknots become
long lines and coaxial stacks bend at every junction.

```{figure} images/layout3d-trna.svg
:alt: 3D-anchored layout of tRNA-Phe
:width: 60%

tRNA-Phe (1EHZ): the acceptor stem stacks on the T arm and the anticodon stem
on the D arm, giving the L without any tRNA-specific rule.
```

:::{note}
`layout3d` does not use templates and does not replace `pdb`: it is meant for
seeing the architecture of a 3D structure, including RNAs that no template
covers, assemblies of several chains and designed nanostructures.
:::

The [`pdb`](./pdb.md) and [`pdb_2d_3d`](./pdb-2d-3d-viewer.md) commands run
this layout too, on the chains they draw, and write it to `layout3d/` in their
output folder. The interactive viewers offer it as an
[alternative 2D layout](./pdb-2d-3d-viewer.md#alternative-2d-layouts), drawn in
the viewer's own style: the positions are the ones of this layout, without
helix names and stack colours.

## Basic usage

```bash
# PDB ID (the mmCIF is downloaded from RCSB, FR3D annotates it)
r2dt.py layout3d 1EHZ output/

# Local mmCIF or PDB file, optionally gzipped
r2dt.py layout3d structure.cif.gz output/ --chains A

# Existing FR3D annotation (the *_stacking.txt next to it is used too)
r2dt.py layout3d 4KZD.cif.gz output/ --chains R --basepairs 4KZD_basepair.txt
```

Outside Docker the command also runs as `python3 -m utils.layout3d`, which
loads only what it needs (see [Development](#development)).

## Options

| Option | Meaning |
|---|---|
| `--basepairs FILE` | FR3D `*_basepair.txt` or RNApolis `annotator -j` JSON. By default FR3D is run on the structure. |
| `--stacking` | Base stacking: an FR3D `*_stacking.txt`, `auto` (default: the FR3D file next to `--basepairs`, or from the FR3D run) or `geometric` (detected from coordinates). |
| `--chains A,B` | Chains to draw (default: all). |
| `--names FILE` | Helix names by residue range, one `name first last` line per helix (default: P1, P2, ... in 5'->3' order). |
| `--prefix`, `--title` | Output file prefix and diagram title (default: structure id and chains). |
| `--no-symmetry` | Treat identical chains as unrelated. |
| `--mode tiled\|axial` | Cn assemblies: a ring of protomer tiles, each in its own best view (default), or one projection down the symmetry axis. |
| `--png` | Also write a PNG. |
| `-v`, `-q` | Log the relaxation rounds; print nothing. |

## Output files

| File | Content |
|---|---|
| `PREFIX.svg` | The diagram. |
| `PREFIX.thumb.svg` | Letter-free thumbnail: backbone, coloured rungs, connectors. |
| `PREFIX.json` | Nucleotide coordinates (one unit is one backbone step, y up), connectors, helices, the metrics and the view below. |
| `fr3d/`, `downloads/` | The FR3D annotation and the downloaded mmCIF, when they were made by the command. |

The SVG is byte-for-byte reproducible for the same input and environment.

## Drawing rules

- **No overlaps.** No two nucleotide centres are closer than one backbone
  step (0.93 of it at worst). A final pass separates any touching ladders and
  moves any still-crowded single-stranded nucleotide to the nearest free spot.
- **Traceable backbone.** Single strands are routed as circular arcs, then
  relaxed with every step at most one unit long. With steps no longer than the
  minimum spacing, two backbone segments cannot cross. A strand whose ends are
  too far apart to span (more than twice its length) becomes a *connector*:
  its two halves hang off the ladders, joined by one arrow.
- **Readable loops.** Internal loops and multiloops inflate towards circles;
  internal-loop strands inside a coaxial stack belong to the rigid ladder.
- **Labels beside helices**, every-10th numbers and 5'/3' ends in free space.
- **Leontis-Westhof symbols** for every non-Watson-Crick pair: circle =
  Watson-Crick edge, square = Hoogsteen, triangle = sugar edge; filled cis,
  open trans. Mixed-edge pairs get one symbol per nucleotide, on its side. G-U
  wobbles are dots, canonical pairs are rungs.

## How it works

1. **Annotate.** FR3D base pairs and base stacking (or an RNApolis JSON).
2. **Helices.** Canonical stems, extended through non-canonical pairs flanked
   by a canonical run of at least two pairs. A duplex of up to three pairs
   that joins two hairpin loops (a loop-loop kiss) is not a helix: both loops
   stay round and its pairs are drawn as lines between them.
3. **Coaxial stacks.** Helix ends are joined by ranked evidence: their
   terminal pairs stack directly, across one junction base, or through a
   column of two or three stacked junction nucleotides (P6 on P4 in the
   *Tetrahymena* intron). Stronger evidence tolerates more misalignment;
   without a stacking column only near-perfect geometry counts. A column is
   overruled when either end stacks more directly on another helix (a kissing
   duplex between two hairpin loops), and a stack is refused when a short
   linker would have to double back past the interface pair.
4. **View.** The plane that keeps helix axes in the plane and helices spread
   out. Cn/Dn assemblies of identical chains: one protomer in its own best
   view, copies placed by a 2D rotation.
5. **Place.** Each stack is a rigid ladder at its projected position, stood
   upright (0 or 90 degrees) unless it is clearly diagonal and upright would
   push it into another ladder, then it keeps 45 degrees; then separated from
   its neighbours. Ladders of a Cn/Dn ring stay on the 45-degree grid of
   their protomer's frame.
6. **Strands.** Route, relax (ladders move only through spacing pushes and
   loop inflation), repair, and the final guarantee pass.

## Metrics

`PREFIX.json` holds, besides the counts of nucleotides, helices and stacks:

**Readability**

- `min_spacing` -- smallest distance between two nucleotides (>= 0.93);
- `connectors` -- backbone steps drawn as arrows;
- `crossings` -- backbone steps or rungs that cross.

**Faithfulness to 3D**, over the helices drawn as ladders (for a tiled ring,
those of one protomer). The reference is one orthographic projection of the
3D structure: the view direction, rotation or reflection, scale and shift
that best explain the drawn helix centres and helix directions together.

- `position_error` -- relative RMS residual of the drawn helix centres against
  the projected 3D centres: 0 is an exact projection, 1 no better than a
  single point;
- `angle_error` -- mean angle in degrees between each drawn helix and its
  projected 3D axis, weighted by length and by how much of the axis lies in
  the plane;
- `neighbours_kept` -- fraction of each helix's (up to) three nearest 3D
  neighbours that are also among its nearest drawn neighbours;
- `coaxial_3d`, `coaxial_in_line`, `coaxial_joined` -- 3D coaxial stacks
  (helix ends joined by a column of stacked bases with at most three junction
  nucleotides, axes within 45 degrees), the fraction of them drawn in line,
  and how many are joined in one ladder.

Some layouts are chaotic: a 1e-6 A change in the coordinates, or another BLAS
build, can flip a discrete choice of the relaxation (which strand becomes a
connector) and move everything after it. Only `coaxial_3d` and
`coaxial_joined` are exactly reproducible across machines. Judge changes to
the method on a set of structures, with jittered repeats:

```bash
python3 -m utils.layout3d.evaluate tests/examples/layout3d --seeds 5 --json before.json
# ... change the code ...
python3 -m utils.layout3d.evaluate tests/examples/layout3d --seeds 5 --compare before.json
```

A set is a folder with a `manifest.tsv` and, per entry, the gzipped mmCIF and
FR3D annotation files, like `tests/examples/layout3d/`.

## View

`view` in `PREFIX.json` is the one view of the 3D structure that the drawing
is closest to: `right` and `up` are the unit vectors, in the coordinates of
the structure file, that the diagram draws as +x and +y. It is the
projection of the faithfulness metrics; with fewer than three helices, too
few to fit one, it is the plane the layout was built in. A mirrored drawing
needs no flag: it is the structure seen from the other side. `view` is
`null` when no single view stands behind the drawing: a ring of tiles, or a
structure without helices.

Looking at the structure from `right` x `up`, with `up` up, shows it the way
it is drawn. The [interactive viewers](./pdb-2d-3d-viewer.md#alternative-2d-layouts)
turn their 3D panel this way when the layout is selected.

## Development

The code is in `utils/layout3d/`, one module per stage (`structure`,
`helices`, `symmetry`, `placement`, `routing`, `relax`, `repair`, `render`,
`export`, `metrics`, `pipeline`, `cli`). The tests are in
`tests/test_layout3d.py`, with inputs and a metrics baseline in
`tests/examples/layout3d/`:

```bash
just test-layout3d          # in Docker
just layout3d-venv          # host virtualenv mirroring the Docker image
.venv-layout3d/bin/python -m unittest tests.test_layout3d
```

The regression tests hold seven structures to the drawing rules (no overlaps,
no crossings, at most `baseline.json`'s connectors plus one, or 5% for large
molecules, for cross-machine noise) and require the same 3D coaxial stacks,
at least as many of them joined in one ladder. After a deliberate change,
rewrite the baseline in Docker and review the diff:

```bash
docker run --rm -v "$(pwd)":/rna/r2dt rnacentral/r2dt \
    bash -c "R2DT_UPDATE_LAYOUT3D_BASELINE=1 python3 -m unittest tests.test_layout3d.TestLayout3dRegression"
```
