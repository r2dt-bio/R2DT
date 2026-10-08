"""Judge the layout method on a set of structures, with its numerical noise.

Some layouts are chaotic: a 1e-6 A change in the coordinates can flip a
discrete choice of the relaxation (which run becomes a connector) and move
everything after it.  One run per structure therefore cannot tell a real
improvement from noise.  This lays out every structure of a set with
``--seeds`` jittered copies of its coordinates (seed 0 is the original) and
reports per-structure medians with ranges, and set totals per seed.

A set is a folder with ``manifest.tsv`` (columns id, chains, names, title;
``-`` for none) and, per id, ``<id>.cif.gz``, ``<id>_basepair.txt`` and
optionally ``<id>_stacking.txt`` (FR3D).  ``tests/examples/layout3d`` is one.

    python -m utils.layout3d.evaluate tests/examples/layout3d --seeds 5 --json new.json
    python -m utils.layout3d.evaluate tests/examples/layout3d --compare old.json
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from utils.layout3d.cli import read_names
from utils.layout3d.pipeline import LayoutOptions, layout_structure
from utils.layout3d.structure import Structure

COUNTS = ("connectors", "crossings", "coaxial_3d", "coaxial_joined", "in_line")
MEANS = ("position_error", "angle_error", "neighbours_kept")


def read_manifest(folder) -> list[dict]:
    """Entries of a set: id, structure and annotation paths, chains, helix names."""
    folder = Path(folder)
    entries = []
    with open(folder / "manifest.tsv") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            stacking = folder / f"{row['id']}_stacking.txt"
            entries.append(
                {
                    "id": row["id"],
                    "structure": str(folder / f"{row['id']}.cif.gz"),
                    "basepairs": str(folder / f"{row['id']}_basepair.txt"),
                    "stacking": str(stacking) if stacking.exists() else None,
                    "chains": (
                        None if row["chains"] == "-" else set(row["chains"].split(","))
                    ),
                    "names": (
                        None if row["names"] == "-" else str(folder / row["names"])
                    ),
                    "title": row.get("title", ""),
                }
            )
    return entries


def options(entry: dict) -> LayoutOptions:
    """Layout options of a set entry."""
    return LayoutOptions(
        chains=entry["chains"],
        names=read_names(entry["names"]) if entry["names"] else None,
        stacking=entry["stacking"],
    )


def run_one(task) -> tuple[str, int, dict]:
    """Lay out one entry with its coordinates jittered by seed (0: unchanged)."""
    entry, seed, jitter = task
    mol = Structure(
        entry["structure"], entry["basepairs"], entry["chains"], entry["stacking"]
    )
    if seed:
        rng = np.random.default_rng(seed)
        for res in mol.res:
            for name in res.atoms:
                res.atoms[name] = res.atoms[name] + rng.normal(scale=jitter, size=3)
    metrics = dict(layout_structure(mol, options(entry)).metrics)
    in_line = metrics["coaxial_in_line"]
    metrics["in_line"] = (
        round(in_line * metrics["coaxial_3d"]) if in_line is not None else 0
    )
    return entry["id"], seed, metrics


def evaluate(folder, seeds=3, jitter=1e-6, jobs=4) -> dict:
    """{id: {seed: metrics}} for every entry of the set."""
    tasks = [(e, s, jitter) for e in read_manifest(folder) for s in range(seeds)]
    with Pool(jobs) as pool:
        rows = pool.map(run_one, tasks)
    out: dict = {}
    for entry_id, seed, metrics in rows:
        out.setdefault(entry_id, {})[str(seed)] = metrics
    return out


def totals(results: dict) -> dict:
    """Per seed: summed counts and mean faithfulness over the set."""
    seeds = sorted(next(iter(results.values())))
    out = {}
    for key in COUNTS + MEANS:
        per_seed = []
        for seed in seeds:
            values = [
                r[seed][key] for r in results.values() if r[seed][key] is not None
            ]
            if key in COUNTS:
                per_seed.append(float(sum(values)))
            else:
                per_seed.append(statistics.mean(values) if values else float("nan"))
        out[key] = per_seed
    return out


def _span(values) -> str:
    values = [v for v in values if v is not None]
    if not values:
        return "-"
    lo, mid, hi = min(values), statistics.median(values), max(values)
    text = f"{mid:.3g}"
    return text if lo == hi else f"{text} [{lo:.3g}-{hi:.3g}]"


def report(results: dict, previous: dict | None = None) -> list[str]:
    """Table lines: per structure (median [range] over seeds), then set totals."""
    keys = (
        ("connectors", "crossings", "min_spacing") + MEANS + ("coaxial_3d", "in_line")
    )
    lines = ["id     " + "  ".join(f"{k:>18s}" for k in keys)]
    for entry_id in sorted(results):
        runs = results[entry_id]
        cells = [_span([runs[s][k] for s in runs]) for k in keys]
        lines.append(f"{entry_id:6s} " + "  ".join(f"{c:>18s}" for c in cells))
    lines.append(
        "set totals (counts summed, faithfulness averaged); median [range] over seeds:"
    )
    now = totals(results)
    before = totals(previous) if previous else {}
    for key, values in now.items():
        line = f"  {key:16s} {_span(values)}"
        if key in before:
            delta = statistics.median(values) - statistics.median(before[key])
            line += f"   was {_span(before[key])}  ({delta:+.3g})"
        lines.append(line)
    return lines


def main():
    """Command line."""
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("folder", nargs="?", default="tests/examples/layout3d")
    ap.add_argument("--seeds", type=int, default=3, help="layouts per structure")
    ap.add_argument("--jitter", type=float, default=1e-6, help="angstrom")
    ap.add_argument("-j", "--jobs", type=int, default=4)
    ap.add_argument("--json", help="save the results here")
    ap.add_argument("--compare", help="results saved earlier with --json")
    args = ap.parse_args()
    results = evaluate(args.folder, args.seeds, args.jitter, args.jobs)
    if args.json:
        with open(args.json, "w") as handle:
            json.dump(results, handle, indent=1)
    previous = None
    if args.compare:
        with open(args.compare) as handle:
            previous = json.load(handle)
    print("\n".join(report(results, previous)))


if __name__ == "__main__":
    main()
