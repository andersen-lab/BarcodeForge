import logging
import os
import sys
from collections.abc import Generator
from contextlib import contextmanager
from pathlib import Path
from typing import Annotated

import typer
from rich.console import Console
from rich.table import Table

from . import __version__
from .auspice_tree_to_table import process_auspice_json
from .external_tools import (
    check_headers,
    check_references,
    ensure_reference_is_first_in_alignment,
    run_fatovcf,
    run_matutils_annotate,
    run_matutils_extract,
    run_matutils_summary,
    run_usher,
)
from .format_tree import TreeFormat, resolve_format, write_newick
from .generate_barcodes import build_barcode
from .mat import check_one_annotation_set, check_paths_start_from_reference
from .plot_barcode import plot_barcode
from .ref_muts import root_mutations

# Not __name__, which is "__main__" under `python -m barcodeforge.cli`.
log = logging.getLogger("barcodeforge.cli")


class ColorFormatter(logging.Formatter):
    """Colours WARNING yellow, ERROR red, or a record's `color` (from `extra=`)."""

    def formatMessage(self, record: logging.LogRecord) -> str:
        text = super().formatMessage(record)
        levels = {logging.WARNING: "yellow", logging.ERROR: "red"}
        color = getattr(record, "color", None) or levels.get(record.levelno)
        return typer.style(text, fg=color) if color else text


@contextmanager
def setup_logging(debug: bool) -> Generator[None]:
    """Logs `[LEVEL] message` to stdout inside the `with` block: BarcodeForge from
    INFO (DEBUG with --debug), other libraries from WARNING.

    Replaces the root handlers, so a handler another library added can't print
    everything twice. Restores them on exit, so none is left on a closed stream.
    """
    root = logging.getLogger()
    package = logging.getLogger("barcodeforge")
    old_handlers, old_root_level, old_package_level = (
        root.handlers[:],
        root.level,
        package.level,
    )
    handler = logging.StreamHandler(sys.stdout)
    # Colour only on a terminal, and not when NO_COLOR is set (no-color.org).
    color = sys.stdout.isatty() and not os.environ.get("NO_COLOR")
    formatter = ColorFormatter if color else logging.Formatter
    handler.setFormatter(formatter("[%(levelname)s] %(message)s"))
    for h in old_handlers:
        root.removeHandler(h)
    root.addHandler(handler)
    root.setLevel(logging.WARNING)
    package.setLevel(logging.DEBUG if debug else logging.INFO)
    try:
        yield
    finally:
        root.removeHandler(handler)
        for h in old_handlers:
            root.addHandler(h)
        root.setLevel(old_root_level)
        package.setLevel(old_package_level)


def log_step(number: int, text: str) -> None:
    log.info(f"Step {number}/7: {text}", extra={"color": "cyan"})


app = typer.Typer(
    no_args_is_help=True,
)


def _print_version(ctx: typer.Context, value: bool) -> None:
    # Shell completion parses the command line without running it
    # (resilient_parsing); printing here would end up in the completion output.
    if value and not ctx.resilient_parsing:
        typer.echo(f"barcodeforge version {__version__}")
        raise typer.Exit()


@app.callback()
def _global_options(
    ctx: typer.Context,
    debug: Annotated[
        bool, typer.Option("--debug/--no-debug", help="Enable debug mode.")
    ] = False,
    version: Annotated[
        bool,
        typer.Option(
            "--version",
            callback=_print_version,
            is_eager=True,
            help="Show the version and exit.",
        ),
    ] = False,
):
    """BarcodeForge CLI"""
    # Undone when Click closes ctx, after the subcommand.
    ctx.with_resource(setup_logging(debug))
    log.debug("Debug mode is ON")


# Options that most runs don't need are listed under this heading in --help.
ADVANCED_OPTIONS = "Advanced options"


@app.command(
    epilog=(
        # Example lines are kept short so Rich doesn't wrap them in 80 columns. The
        # last paragraph must stay unindented: Typer removes the indent shared by
        # every line after the first.
        "Examples:\n\n"
        "    barcodeforge barcode reference.fasta tree.nwk \\\n"
        "        --alignment aligned.fasta --lineages lineages.tsv \\\n"
        "        --threads 4 --prefix RSVa\n\n"
        "    barcodeforge barcode reference.fasta tree.pb --prefix RSVa\n\n"
        "Both write RSVa-barcode.feather, RSVa-barcode_plot.pdf and auspice_tree.json. "
        "Other intermediate files go in barcodeforge_workdir/."
    )
)
def barcode(
    barcode_reference: Annotated[
        Path,
        typer.Argument(
            metavar="BARCODE_REFERENCE",
            exists=True,
            dir_okay=False,
            readable=True,
            help="The sequence the barcode's mutations are relative to (FASTA).",
        ),
    ],
    tree: Annotated[
        Path,
        typer.Argument(
            metavar="TREE",
            exists=True,
            dir_okay=False,
            readable=True,
            help="Tree of the sequences: Newick, Nexus, or an UShER "
            "mutation-annotated tree (.pb).",
        ),
    ],
    alignment: Annotated[
        Path | None,
        typer.Option(
            "--alignment",
            metavar="FASTA",
            exists=True,
            dir_okay=False,
            readable=True,
            help="Sequences aligned to BARCODE_REFERENCE, or to --alignment-reference "
            "if given. Required for Newick and Nexus trees; not used with a "
            "mutation-annotated tree. That reference is added as the first sequence "
            "if it is missing.",
        ),
    ] = None,
    lineages: Annotated[
        Path | None,
        typer.Option(
            "--lineages",
            metavar="TSV",
            exists=True,
            dir_okay=False,
            readable=True,
            help="Tab-separated file with no header: lineage name, then sample name. "
            "Required for Newick and Nexus trees. A mutation-annotated tree can use "
            "its own lineage annotations instead.",
        ),
    ] = None,
    alignment_reference: Annotated[
        Path | None,
        typer.Option(
            "--alignment-reference",
            metavar="FASTA",
            exists=True,
            dir_okay=False,
            readable=True,
            rich_help_panel=ADVANCED_OPTIONS,
            help="The sequence the tree is numbered on, if it isn't "
            "BARCODE_REFERENCE: the one --alignment was made against, or a "
            "mutation-annotated tree was built on. BARCODE_REFERENCE must then be as "
            "long, numbered the same way, and neither may have gaps.",
        ),
    ] = None,
    tree_format: Annotated[
        TreeFormat | None,
        typer.Option(
            "-t",
            "--tree-format",
            case_sensitive=False,
            help="Specify the format of the tree file (newick, nexus or mat). By "
            "default it's taken from the file extension.",
        ),
    ] = None,
    usher_args: Annotated[
        str,
        typer.Option(
            "-u",
            "--usher-args",
            metavar="TEXT",
            rich_help_panel=ADVANCED_OPTIONS,
            help="Additional arguments to pass to usher (e.g., '-U -l'). Quote multiple "
            "arguments. Not used with a mutation-annotated tree.",
        ),
    ] = "",
    threads: Annotated[
        int,
        typer.Option(
            "-T",
            "--threads",
            min=1,
            metavar="INT",
            help="Number of CPUs/threads to use.",
        ),
    ] = 8,
    matutils_overlap: Annotated[
        float,
        typer.Option(
            "-m",
            "--matutils-overlap",
            min=0.0,
            max=1.0,
            metavar="FLOAT",
            rich_help_panel=ADVANCED_OPTIONS,
            help="Value for --set-overlap in matUtils annotate, which runs when "
            "--lineages is given.",
        ),
    ] = 0,
    prefix: Annotated[
        str,
        typer.Option(
            "-p",
            "--prefix",
            metavar="TEXT",
            help="Prefix to add to lineage names in the barcode file.",
        ),
    ] = "",
    plot_chunk_size: Annotated[
        int,
        typer.Option(
            "-c",
            "--plot-chunk-size",
            metavar="INTEGER",
            rich_help_panel=ADVANCED_OPTIONS,
            help="Number of mutations to render in each plot chunk. Use -1 for no chunking.",
        ),
    ] = 100,
):
    """Process barcode data, including VCF generation, tree formatting, USHER placement, matUtils annotation, and matUtils extraction. An UShER mutation-annotated tree already has its samples placed, so it goes straight to matUtils and doesn't need an alignment."""
    # The pipeline below works with string paths.
    barcode_reference_path = str(barcode_reference)
    alignment_reference_path = str(alignment_reference or barcode_reference)
    tree_path = str(tree)
    clean_prefix = prefix.strip()
    intermediate_dir = "barcodeforge_workdir"
    auspice_json_path = "auspice_tree.json"

    inputs = Table(title=f"BarcodeForge {__version__}", show_header=False)
    inputs.add_column()
    # Wrap long paths instead of cutting them off with "…".
    inputs.add_column(overflow="fold")
    inputs.add_row("Barcode reference", barcode_reference_path)
    if alignment_reference:
        inputs.add_row("Alignment reference", alignment_reference_path)
    if alignment:
        inputs.add_row("Alignment", str(alignment))
    inputs.add_row("Tree", tree_path)
    if lineages:
        inputs.add_row("Lineages", str(lineages))
    if clean_prefix:
        inputs.add_row("Lineage prefix", clean_prefix)
    # Show paths as written: "[...]" would otherwise be read as Rich markup.
    Console(markup=False, emoji=False).print(inputs)

    resolved_tree_format = resolve_format(tree_path, tree_format)
    is_mat = resolved_tree_format == TreeFormat.MAT
    if is_mat:
        for name, value in (("--alignment", alignment), ("--usher-args", usher_args)):
            if value:
                log.warning(
                    f"{name} isn't used with a mutation-annotated tree. Skipping it."
                )
        if matutils_overlap and lineages is None:
            log.warning("--matutils-overlap is only used with --lineages. Skipping it.")
    else:
        for name, value in (("--alignment", alignment), ("--lineages", lineages)):
            if value is None:
                raise typer.BadParameter(
                    f"{name} is required with a {resolved_tree_format} tree."
                )

    # First, so bad references fail before anything runs.
    check_references(barcode_reference_path, alignment_reference_path)

    os.makedirs(intermediate_dir, exist_ok=True)
    log.info(f"Intermediate files go in {intermediate_dir}/")

    if is_mat:
        # usher writes a mutation-annotated tree, so this one starts at step 4.
        log.info(
            "The tree is mutation-annotated, with its samples placed already, so "
            "steps 1-3 (tree, faToVcf and usher) are skipped."
        )
        tree_pb_path = tree_path
    else:
        # First, so a bad tree fails before faToVcf runs.
        log_step(1, "Preparing the tree")
        newick_path = os.path.join(intermediate_dir, "converted_tree.nwk")
        write_newick(tree_path, newick_path, resolved_tree_format)
        log.debug(f"Wrote the Newick tree to {newick_path}")

        log_step(2, "Calling variants from the alignment (faToVcf)")
        # faToVcf takes the first sequence as the reference.
        alignment_path = ensure_reference_is_first_in_alignment(
            alignment_reference_path,
            str(alignment),
            os.path.join(intermediate_dir, "alignment_with_reference.fasta"),
        )
        # Before the slow steps, so bad inputs fail early.
        check_headers(
            alignment_path, {alignment_reference_path, barcode_reference_path}
        )
        vcf_path = run_fatovcf(alignment_path, workdir=intermediate_dir)

        log_step(3, "Placing samples on the tree (usher)")
        tree_pb_path = run_usher(
            newick_path,
            vcf_path,
            workdir=intermediate_dir,
            threads=threads,
            usher_args=usher_args,
        )

    # Always for a Newick or Nexus tree; a mutation-annotated tree can use its own.
    if lineages:
        log_step(4, "Annotating lineages on the tree (matUtils annotate)")
        tree_pb_path = run_matutils_annotate(
            tree_pb_path,
            str(lineages),
            workdir=intermediate_dir,
            overlap=matutils_overlap,
            threads=threads,
        )
    else:
        log_step(4, "Checking the tree's lineage annotations (matUtils summary)")
        sample_clades_path = run_matutils_summary(
            tree_pb_path, workdir=intermediate_dir, threads=threads
        )
        check_one_annotation_set(sample_clades_path)

    log_step(5, "Extracting lineage paths (matUtils extract)")
    lineage_paths_path, sample_paths_path = run_matutils_extract(
        tree_pb_path,
        workdir=intermediate_dir,
        threads=threads,
        auspice_json_path=auspice_json_path,
    )

    log_step(6, "Finding mutations between the barcode reference and the tree's root")
    root_muts = root_mutations(
        sample_paths_path, barcode_reference_path, alignment_reference_path
    )
    if is_mat:
        # usher numbered the Newick route's tree on the alignment reference. A
        # mutation-annotated tree may have been built on another reference.
        check_paths_start_from_reference(
            lineage_paths_path, barcode_reference_path, root_muts
        )

    log_step(7, "Building barcodes and plot")
    base_name = f"{clean_prefix}-barcode" if clean_prefix else "barcode"
    barcode_path = f"{base_name}.feather"
    plot_output_path = f"{base_name}_plot.pdf"

    barcode = build_barcode(
        lineage_paths_path, extra_mutations=root_muts, prefix=clean_prefix
    )
    # Freyja reads the lineage names from the "index" column.
    barcode.reset_index(names="index").to_feather(barcode_path)
    log.debug(f"Wrote the barcode to {barcode_path}")
    plotted = plot_barcode(barcode, plot_output_path, chunk_size=plot_chunk_size)

    outputs = [barcode_path, plot_output_path, auspice_json_path]
    if not plotted:
        outputs.remove(plot_output_path)
    log.info(f"Done. Wrote {', '.join(outputs)}")


@app.command(
    epilog=(
        "Example:\n\n"
        "    barcodeforge extract-auspice-data auspice.json \\\n"
        "        --attributes country --output_tree_path tree.nwk \\\n"
        "        --output_metadata_path metadata.tsv\n\n"
        # Must stay unindented; see the comment on barcode's epilog.
        "This writes tree.nwk and metadata.tsv (columns: name, country). Without "
        "--attributes, the columns are taken from the attributes on the tree root."
    )
)
def extract_auspice_data(
    auspice_json_path: Annotated[
        Path,
        typer.Argument(
            metavar="AUSPICE_JSON_PATH",
            exists=True,
            dir_okay=False,
            readable=True,
            help="Auspice JSON file, for example from a Nextstrain build.",
        ),
    ],
    # These flags keep their underscores (Typer would otherwise turn `_` into `-`):
    # Freyja-process-barcodes calls them by these exact names.
    output_metadata_path: Annotated[
        str,
        typer.Option(
            "--output_metadata_path",
            metavar="PATH",
            help="Path to save the metadata table (TSV format).",
        ),
    ] = "metadata.tsv",
    output_tree_path: Annotated[
        str,
        typer.Option(
            "--output_tree_path",
            metavar="PATH",
            help="Path to save the tree in Newick format.",
        ),
    ] = "tree.nwk",
    include_internal_nodes: Annotated[
        bool,
        typer.Option(
            "--include_internal_nodes",
            help="Include internal nodes in the output tree.",
        ),
    ] = False,
    attributes: Annotated[
        list[str] | None,
        typer.Option(
            "--attributes",
            metavar="TEXT",
            help="Attributes to include in the metadata table (e.g., 'country', 'date').",
        ),
    ] = None,
):
    """
    Extract metadata and tree from an Auspice JSON file.
    Inspired by Dr. John Huddleston's Gist on processing Auspice JSON files.
    Source: https://gist.github.com/huddlej/5d7bd023d3807c698bd18c706974f2db
    """
    log.info(f"Processing Auspice JSON file: {auspice_json_path}")
    process_auspice_json(
        tree_json_path=str(auspice_json_path),
        output_metadata_path=output_metadata_path,
        output_tree_path=output_tree_path,
        include_internal_nodes=include_internal_nodes,
        attributes=attributes or None,
    )


if __name__ == "__main__":
    app()
