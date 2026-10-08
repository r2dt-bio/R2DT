# layout3d test fixtures

Inputs for `tests/test_layout3d.py`.

| Entry | Chain(s) | What | Used for |
|---|---|---|---|
| 1EHZ | A | yeast tRNA-Phe | tRNA L, modified nucleotides, both annotation readers |
| 4KZD | R | Spinach aptamer | small single chain |
| 1GID | B | Tetrahymena P4-P6 domain | coaxial stacks through junctions |
| 6QYZ | all | phi29 pRNA pentamer | C5 symmetry, tiled ring |
| 8BTZ | A | paranemic-crossover RNA triangle | nanostructure with connectors |
| 8TVZ | C | RNA origami 3-helix tile | kissing loops, long chain |
| 7EZ0 | N | Tetrahymena group I intron | P6 stacked on P4 |

- `<ID>.cif.gz`: the RCSB mmCIF, unmodified, gzipped.
- `<ID>_basepair.txt`, `<ID>_stacking.txt`: FR3D annotations, from
  `python -m fr3d.classifiers.NA_pairwise_interactions -c basepair,stacking`
  with FR3D-python at the commit pinned in the `Dockerfile` (`FR3D_COMMIT`).
- `1EHZ_rnapolis.json`: RNApolis `annotator -j` output for 1EHZ.
- `names_trna.txt`, `names_tetra.txt`: helix names by residue range
  (`name first last`), passed with `--names`.
- `baseline.json`: per-structure metrics the regression tests compare
  against.  Regenerate it after a deliberate change with
  `R2DT_UPDATE_LAYOUT3D_BASELINE=1 python3 -m unittest tests.test_layout3d`
  and review the diff.
