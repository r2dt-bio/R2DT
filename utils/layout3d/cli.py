"""Command line: ``r2dt.py layout3d`` (also ``python -m utils.layout3d``).

The layout pipeline (numpy, scipy, gemmi, matplotlib) is imported only when
the command runs, so registering the command costs R2DT nothing at startup.
"""

from __future__ import annotations

from pathlib import Path

import click  # pylint: disable=import-error
from rich import print as rprint

from utils import fr3d as fr3d_utils
from utils import pdb_fetch


def read_names(path) -> list[tuple[str, int, int]]:
    """Helix names from 'name first last' lines (other lines are ignored)."""
    with open(path) as handle:
        rows = [line.split() for line in handle]
    return [(p[0], int(p[1]), int(p[2])) for p in rows if len(p) == 3]


def structure_id(path: Path) -> str:
    """File name without .gz and the structure extension: 1EHZ.cif.gz -> 1EHZ."""
    name = path.name
    for ext in (".gz", ".cif", ".pdb", ".ent"):
        if name.lower().endswith(ext):
            name = name[: -len(ext)]
    return name


def fetch_structure(structure: str, output: Path, quiet: bool) -> Path:
    """A local structure file, or the mmCIF of a PDB ID downloaded to output/downloads."""
    if pdb_fetch.is_local_structure_file(structure):
        path = Path(structure)
        if not path.exists():
            raise click.BadParameter(f"{structure} not found", param_hint="STRUCTURE")
        return path
    if not pdb_fetch.validate_pdb_id(structure):
        raise click.BadParameter(
            f"{structure} is neither a structure file nor a PDB ID",
            param_hint="STRUCTURE",
        )
    path, _ = pdb_fetch.download_structure(
        structure, output / "downloads", prefer_format="cif"
    )
    if path is None:
        raise click.ClickException(f"Could not download {structure} from RCSB")
    if not quiet:
        rprint(f"Downloaded {structure} to {path}")
    return path


def annotate(path: Path, output: Path, quiet: bool) -> str:
    """Run FR3D (base pairs and stacking) into output/fr3d; returns the base-pair file."""
    if not quiet:
        rprint("Annotating base pairs and stacking with FR3D")
    basepairs = fr3d_utils.run_fr3d(
        str(path), str(output / "fr3d"), category="basepair,stacking", quiet=True
    )
    if basepairs is None:
        raise click.ClickException(f"FR3D could not annotate {path}")
    return basepairs


def stacking_source(option: str, basepairs: str) -> str | None:
    """FR3D stacking file to use, or None to detect stacking from coordinates.

    'auto' takes the ``*_stacking.txt`` written next to an FR3D
    ``*_basepair.txt``; an RNApolis JSON carries its own stacking.
    """
    from utils.layout3d.structure import (  # pylint: disable=import-outside-toplevel
        sibling_stacking_file,
    )

    if option == "geometric" or not str(basepairs).endswith(".txt"):
        return None
    if option == "auto":
        sibling = sibling_stacking_file(basepairs)
        return str(sibling) if sibling else None
    return option


@click.command("layout3d")
@click.argument("structure", type=click.STRING)
@click.argument("output-folder", type=click.Path(file_okay=False))
@click.option(
    "--basepairs",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="FR3D *_basepair.txt or RNApolis annotator JSON (default: run FR3D).",
)
@click.option(
    "--stacking",
    default="auto",
    show_default=True,
    help=(
        "Base stacking: an FR3D *_stacking.txt, 'auto' (the FR3D file next to "
        "--basepairs, if any) or 'geometric' (detected from coordinates)."
    ),
)
@click.option("--chains", default=None, help="Comma-separated chains to draw.")
@click.option(
    "--names",
    "names_file",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="File of 'name first last' lines naming helices by residue range.",
)
@click.option(
    "--prefix", default=None, help="Output file prefix (default: structure id_chains)."
)
@click.option("--title", default=None, help="Diagram title (default: the prefix).")
@click.option(
    "--no-symmetry", is_flag=True, default=False, help="Ignore Cn/Dn symmetry."
)
@click.option(
    "--mode",
    type=click.Choice(["tiled", "axial"]),
    default="tiled",
    show_default=True,
    help="Cn assemblies: ring of protomer tiles, or one projection down the axis.",
)
@click.option("--png", is_flag=True, default=False, help="Also write a PNG.")
@click.option("--verbose", "-v", is_flag=True, default=False, help="Log relaxation.")
@click.option("--quiet", "-q", is_flag=True, default=False)
# pylint: disable=too-many-arguments,too-many-positional-arguments,too-many-locals
def layout3d(
    structure,
    output_folder,
    basepairs,
    stacking,
    chains,
    names_file,
    prefix,
    title,
    no_symmetry,
    mode,
    png,
    verbose,
    quiet,
):
    """
    Draw a 3D structure as a 2D diagram with its helices placed as in 3D.

    Every helix -- nested, pseudoknotted, kissing or intermolecular -- is a
    straight ladder at its projected 3D position, coaxial stacks are drawn in
    line, and the backbone is threaded between the ladders.  STRUCTURE is an
    mmCIF/PDB file (optionally gzipped) or a PDB ID.  Writes PREFIX.svg (the
    diagram), PREFIX.thumb.svg (letter-free thumbnail) and PREFIX.json
    (coordinates and metrics) to OUTPUT_FOLDER.

    Examples:

        r2dt.py layout3d 1EHZ output/

        r2dt.py layout3d 4KZD.cif.gz output/ --chains R --basepairs 4KZD_basepair.txt
    """
    # pylint: disable=import-outside-toplevel
    from utils.layout3d.pipeline import (
        LayoutOptions,
        compute_layout,
        summary,
        write_outputs,
    )

    output = Path(output_folder)
    output.mkdir(parents=True, exist_ok=True)
    path = fetch_structure(structure, output, quiet)
    if basepairs is None:
        basepairs = annotate(path, output, quiet)
    prefix = prefix or structure_id(path) + (
        "_" + chains.replace(",", "-") if chains else ""
    )
    options = LayoutOptions(
        chains=set(chains.split(",")) if chains else None,
        names=read_names(names_file) if names_file else None,
        symmetry=not no_symmetry,
        mode=mode,
        stacking=stacking_source(stacking, basepairs),
        verbose=verbose and not quiet,
    )
    try:
        result = compute_layout(path, basepairs, options)
    except ValueError as err:
        raise click.ClickException(str(err)) from err
    diagram = output / f"{prefix}.{'png' if png else 'svg'}"
    write_outputs(
        result,
        svg=diagram,
        thumb=output / f"{prefix}.thumb.svg",
        json_path=output / f"{prefix}.json",
        title=title or prefix,
    )
    if not quiet:
        for line in summary(result, prefix):
            click.echo(line)
        rprint(f"[green]Diagram:[/green] {output / (prefix + '.svg')}")
