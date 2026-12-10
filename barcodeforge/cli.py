import os
import shlex
from pathlib import Path
from typing import Annotated, assert_never

import typer

from . import __version__
from .auspice_tree_to_table import process_auspice_json
from .format_tree import convert_nexus_to_newick
from .generate_barcodes import create_barcodes_from_lineage_paths
from .plot_barcode import create_barcode_plot
from .ref_muts import process_and_reroot_lineages
from .utils import (
    TreeFormat,
    ensure_reference_is_first_in_alignment,
    print_debug,
    print_info,
    print_success,
    resolve_tree_format,
    run_subprocess_command,
)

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
    ctx.obj = {"DEBUG": debug}
    if debug:
        print_debug("Debug mode is ON")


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
    ctx: typer.Context,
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
    is_debug = ctx.obj.get("DEBUG", False) if ctx.obj else False
    # The pipeline below works with string paths.
    reference_genome_path = str(reference_genome)
    alignment_path = str(alignment)
    tree_path = str(tree)
    lineages_path = str(lineages)

    print_info(f"Reference Genome:\t{reference_genome_path}", bold=True)
    print_info(f"Alignment:\t\t{alignment_path}", bold=True)
    print_info(f"Tree:\t\t\t{tree_path}", bold=True)
    print_info(f"Lineages:\t\t{lineages_path}", bold=True)

    # Use utility function to resolve tree format
    resolved_tree_format = resolve_tree_format(tree_path, tree_format, is_debug)

    # Directory for intermediate files
    intermediate_dir = "barcodeforge_workdir"
    os.makedirs(intermediate_dir, exist_ok=True)

    # faToVcf uses the first sequence in the alignment as the reference for calling
    # variants. If the reference genome is not already first, prepend it and use the
    # corrected alignment (written to the workdir) for the rest of the pipeline.
    alignment_path = ensure_reference_is_first_in_alignment(
        reference_genome_path,
        alignment_path,
        os.path.join(intermediate_dir, "alignment_with_reference.fasta"),
        is_debug,
    )

    # Run faToVcf command using utility function
    fatovcf_output_vcf = os.path.join(intermediate_dir, "aligned.vcf")
    fatovcf_cmd = ["faToVcf", alignment_path, fatovcf_output_vcf]
    run_subprocess_command(
        fatovcf_cmd,
        is_debug,
        success_message=f"Successfully created VCF file: {fatovcf_output_vcf}",
        error_message_prefix="Error running faToVcf",
    )

    output_converted_tree_path = os.path.join(intermediate_dir, "converted_tree.nwk")
    usher_output_pb = os.path.join(intermediate_dir, "tree.pb")

    match resolved_tree_format:
        case TreeFormat.NEXUS:
            if is_debug:
                print_info(
                    f"Converting Nexus tree ({tree_path}) to Newick format at {output_converted_tree_path}..."
                )
            convert_nexus_to_newick(
                input_file=tree_path,
                output_file=output_converted_tree_path,
                input_format=TreeFormat.NEXUS,
            )
            print_success(f"Converted tree saved to {output_converted_tree_path}")
        case TreeFormat.NEWICK:
            if is_debug:
                print_info(
                    f"Processing Newick tree ({tree_path}) to {output_converted_tree_path}..."
                )
            convert_nexus_to_newick(
                input_file=tree_path,
                output_file=output_converted_tree_path,
                input_format=TreeFormat.NEWICK,
            )
            print_success(
                f"Processed tree saved to {output_converted_tree_path} (if conversion/reformatting occurred)"
            )
        case _:
            # ty reports an error here if a TreeFormat member has no case above.
            assert_never(resolved_tree_format)

    # Run usher command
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

    run_subprocess_command(
        usher_cmd,
        is_debug,
        success_message=f"Successfully ran USHER. Output protobuf: {usher_output_pb}",
        error_message_prefix="Error running USHER",
    )

    # Run matUtils annotate command
    matutils_annotate_cmd = ["matUtils", "annotate"]

    # Specific args for annotate
    matutils_annotate_cmd.extend(
        [
            "--set-overlap",
            str(matutils_overlap),
            "-i",
            usher_output_pb,  # Input protobuf from usher
            "-c",
            lineages_path,  # Input clades/lineages file
            "-o",
            os.path.join(
                intermediate_dir, "annotated_tree.pb"
            ),  # Output annotated protobuf
            "-T",
            str(threads),  # Number of threads
        ]
    )

    run_subprocess_command(
        matutils_annotate_cmd,
        is_debug,
        success_message="Successfully ran matUtils annotate. Output: annotated_tree.pb",
        error_message_prefix="Error running matUtils annotate",
    )

    # Run matUtils extract command
    matutils_extract_cmd = ["matUtils", "extract"]

    matutils_extract_cmd.extend(
        [
            "-i",
            os.path.join(
                intermediate_dir, "annotated_tree.pb"
            ),  # Input annotated protobuf
            "-C",
            os.path.join(intermediate_dir, "lineagePaths.txt"),
            "-S",
            os.path.join(intermediate_dir, "samplePaths.txt"),
            "-j",
            "auspice_tree.json",
            "-T",
            str(threads),  # Number of threads
        ]
    )

    run_subprocess_command(
        matutils_extract_cmd,
        is_debug,
        success_message="Successfully ran matUtils extract. Outputs: lineagePaths.txt, samplePaths.txt, auspice_tree.json",
        error_message_prefix="Error running matUtils extract",
    )

    process_and_reroot_lineages(
        debug=is_debug,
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

    # Determine base name for output files
    clean_prefix = prefix.strip()
    if clean_prefix:
        print_info(f"Using prefix '{clean_prefix}' for lineage names in barcodes...")
        base_name = f"{clean_prefix}-barcode"
    else:
        print_info("No prefix provided for lineage names in barcodes.")
        base_name = "barcode"

    csv_path = f"{base_name}.csv"
    plot_output_path = f"{base_name}_plot.pdf"

    create_barcodes_from_lineage_paths(
        debug=is_debug,
        input_file_path=os.path.join(intermediate_dir, "rerooted_lineage_paths.txt"),
        output_file_path=csv_path,
        prefix=clean_prefix,
    )
    create_barcode_plot(
        debug=is_debug,
        input_file_path=csv_path,
        chunk_size=plot_chunk_size,
        output_file_path=plot_output_path,
    )

    print_success(
        f"Generated barcodes are saved to '{csv_path}' and plot saved to '{plot_output_path}'"
    )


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
    print_info(f"Processing Auspice JSON file:\t{auspice_json_path}", bold=True)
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
