import logging
import os
import shlex
from pathlib import Path
from typing import Annotated, assert_never

import typer
from rich.console import Console
from rich.table import Table

from . import __version__
from .auspice_tree_to_table import process_auspice_json
from .format_tree import convert_nexus_to_newick
from .generate_barcodes import create_barcodes_from_lineage_paths
from .plot_barcode import create_barcode_plot
from .ref_muts import process_and_reroot_lineages
from .utils import (
    TreeFormat,
    ensure_reference_is_first_in_alignment,
    resolve_tree_format,
    run_subprocess_command,
    setup_logging,
)

# Not __name__, which is "__main__" under `python -m barcodeforge.cli`.
log = logging.getLogger("barcodeforge.cli")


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
        "Example:\n\n"
        "    barcodeforge barcode reference.fasta aligned.fasta tree.nwk \\\n"
        "        lineages.tsv --threads 4 --prefix RSVa\n\n"
        "This writes RSVa-barcode.csv, RSVa-barcode_plot.pdf and auspice_tree.json. "
        "Other intermediate files go in barcodeforge_workdir/."
    )
)
def barcode(
    reference_genome: Annotated[
        Path,
        typer.Argument(
            metavar="REFERENCE_GENOME",
            exists=True,
            dir_okay=False,
            readable=True,
            help="Reference genome (FASTA).",
        ),
    ],
    alignment: Annotated[
        Path,
        typer.Argument(
            metavar="ALIGNMENT",
            exists=True,
            dir_okay=False,
            readable=True,
            help="Sequences aligned to the reference (FASTA). The reference is added "
            "as the first sequence if it is missing.",
        ),
    ],
    tree: Annotated[
        Path,
        typer.Argument(
            metavar="TREE",
            exists=True,
            dir_okay=False,
            readable=True,
            help="Tree of the sequences (Newick or Nexus).",
        ),
    ],
    lineages: Annotated[
        Path,
        typer.Argument(
            metavar="LINEAGES",
            exists=True,
            dir_okay=False,
            readable=True,
            help="Tab-separated file with no header: lineage name, then sample name.",
        ),
    ],
    tree_format: Annotated[
        TreeFormat | None,
        typer.Option(
            "-t",
            "--tree-format",
            case_sensitive=False,
            help="Specify the format of the tree file (newick or nexus)",
        ),
    ] = None,
    usher_args: Annotated[
        str,
        typer.Option(
            "-u",
            "--usher-args",
            metavar="TEXT",
            rich_help_panel=ADVANCED_OPTIONS,
            help="Additional arguments to pass to usher (e.g., '-U -l'). Quote multiple arguments.",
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
            help="Value for --set-overlap in matUtils annotate.",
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
    """Process barcode data, including VCF generation, tree formatting, USHER placement, matUtils annotation, and matUtils extraction."""
    # The pipeline below works with string paths.
    reference_genome_path = str(reference_genome)
    alignment_path = str(alignment)
    tree_path = str(tree)
    lineages_path = str(lineages)
    clean_prefix = prefix.strip()
    intermediate_dir = "barcodeforge_workdir"

    inputs = Table(title=f"BarcodeForge {__version__}", show_header=False)
    inputs.add_column()
    # Wrap long paths instead of cutting them off with "…".
    inputs.add_column(overflow="fold")
    inputs.add_row("Reference genome", reference_genome_path)
    inputs.add_row("Alignment", alignment_path)
    inputs.add_row("Tree", tree_path)
    inputs.add_row("Lineages", lineages_path)
    if clean_prefix:
        inputs.add_row("Lineage prefix", clean_prefix)
    # Show paths as written: "[...]" would otherwise be read as Rich markup.
    Console(markup=False, emoji=False).print(inputs)

    resolved_tree_format = resolve_tree_format(tree_path, tree_format)

    os.makedirs(intermediate_dir, exist_ok=True)
    log.info(f"Intermediate files go in {intermediate_dir}/")

    log_step(1, "Calling variants from the alignment (faToVcf)")

    # faToVcf takes the first sequence as the reference.
    alignment_path = ensure_reference_is_first_in_alignment(
        reference_genome_path,
        alignment_path,
        os.path.join(intermediate_dir, "alignment_with_reference.fasta"),
    )

    fatovcf_output_vcf = os.path.join(intermediate_dir, "aligned.vcf")
    fatovcf_cmd = ["faToVcf", alignment_path, fatovcf_output_vcf]
    run_subprocess_command(fatovcf_cmd, error_message_prefix="Error running faToVcf")

    log_step(2, "Preparing the tree")

    output_converted_tree_path = os.path.join(intermediate_dir, "converted_tree.nwk")
    usher_output_pb = os.path.join(intermediate_dir, "tree.pb")

    match resolved_tree_format:
        case TreeFormat.NEXUS:
            log.debug(
                f"Converting Nexus tree ({tree_path}) to Newick format at {output_converted_tree_path}..."
            )
            convert_nexus_to_newick(
                input_file=tree_path,
                output_file=output_converted_tree_path,
                input_format=TreeFormat.NEXUS,
            )
            log.debug(f"Wrote the Newick tree to {output_converted_tree_path}")
        case TreeFormat.NEWICK:
            log.debug(
                f"Processing Newick tree ({tree_path}) to {output_converted_tree_path}..."
            )
            convert_nexus_to_newick(
                input_file=tree_path,
                output_file=output_converted_tree_path,
                input_format=TreeFormat.NEWICK,
            )
            log.debug(f"Wrote the Newick tree to {output_converted_tree_path}")
        case _:
            # ty reports an error here if a TreeFormat member has no case above.
            assert_never(resolved_tree_format)

    usher_cmd = ["usher"]
    if usher_args:
        usher_cmd.extend(shlex.split(usher_args))
    usher_cmd.extend(
        [
            "-t",
            output_converted_tree_path,
            "-v",
            fatovcf_output_vcf,
            "-o",
            usher_output_pb,
            "-T",
            str(threads),
        ]
    )

    log_step(3, "Placing samples on the tree (usher)")
    run_subprocess_command(usher_cmd, error_message_prefix="Error running USHER")

    annotated_pb = os.path.join(intermediate_dir, "annotated_tree.pb")
    matutils_annotate_cmd = [
        "matUtils",
        "annotate",
        "--set-overlap",
        str(matutils_overlap),
        "-i",
        usher_output_pb,
        "-c",
        lineages_path,
        "-o",
        annotated_pb,
        "-T",
        str(threads),
    ]

    log_step(4, "Annotating lineages on the tree (matUtils annotate)")
    run_subprocess_command(
        matutils_annotate_cmd, error_message_prefix="Error running matUtils annotate"
    )

    matutils_extract_cmd = [
        "matUtils",
        "extract",
        "-i",
        annotated_pb,
        "-C",
        os.path.join(intermediate_dir, "lineagePaths.txt"),
        "-S",
        os.path.join(intermediate_dir, "samplePaths.txt"),
        "-j",
        "auspice_tree.json",
        "-T",
        str(threads),
    ]

    log_step(5, "Extracting lineage paths (matUtils extract)")
    run_subprocess_command(
        matutils_extract_cmd, error_message_prefix="Error running matUtils extract"
    )

    log_step(6, "Rerooting lineage paths")
    process_and_reroot_lineages(
        sample_muts_path=os.path.join(intermediate_dir, "samplePaths.txt"),
        reference_fasta_path=reference_genome_path,
        sequences_fasta_path=alignment_path,
        input_lineage_paths_path=os.path.join(intermediate_dir, "lineagePaths.txt"),
        output_additional_muts_path=os.path.join(
            intermediate_dir, "additional_mutations.tsv"
        ),
        output_rerooted_lineage_paths_path=os.path.join(
            intermediate_dir, "rerooted_lineage_paths.txt"
        ),
    )

    log_step(7, "Building barcodes and plot")
    base_name = f"{clean_prefix}-barcode" if clean_prefix else "barcode"
    csv_path = f"{base_name}.csv"
    plot_output_path = f"{base_name}_plot.pdf"

    create_barcodes_from_lineage_paths(
        input_file_path=os.path.join(intermediate_dir, "rerooted_lineage_paths.txt"),
        output_file_path=csv_path,
        prefix=clean_prefix,
    )
    plotted = create_barcode_plot(
        input_file_path=csv_path,
        chunk_size=plot_chunk_size,
        output_file_path=plot_output_path,
    )

    outputs = [csv_path, plot_output_path, "auspice_tree.json"]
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
        attributes=list(attributes) if attributes else None,
    )


def main():
    """Entry point for the CLI application."""
    app()


if __name__ == "__main__":
    main()
