import logging
import os
import re
import subprocess
import sys
from collections.abc import Generator
from contextlib import contextmanager
from enum import StrEnum

import typer
from Bio import SeqIO

log = logging.getLogger(__name__)


@contextmanager
def setup_logging(debug: bool) -> Generator[None]:
    """Prints log messages to stdout as `[LEVEL] message` inside the `with` block.

    Shows BarcodeForge's DEBUG messages and up with `--debug`, INFO and up
    otherwise. Other libraries' messages are shown from WARNING up.

    The root logger's handlers are replaced, not added to: ete4 sets up its own
    when it is imported (INFO and up, to stderr, with timestamps), which would
    print every message a second time. The previous handlers and levels are put
    back when the block exits, so nothing is left writing to a stream that has
    since closed (for example a test's captured output).
    """
    root = logging.getLogger()
    package = logging.getLogger("barcodeforge")
    old_handlers, old_root_level, old_package_level = (
        root.handlers[:],
        root.level,
        package.level,
    )
    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(logging.Formatter("[%(levelname)s] %(message)s"))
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


class TreeFormat(StrEnum):
    """Tree file formats accepted by `--tree-format`.

    Members are plain strings ("newick", "nexus"), so they can be passed straight to
    dendropy and compared with string literals.
    """

    NEWICK = "newick"
    NEXUS = "nexus"


def resolve_tree_format(tree_path: str, specified_format: str | None) -> TreeFormat:
    """
    Resolves the format of a phylogenetic tree file based on its extension or specified_format.
    Args:
        tree_path (str): Path to the tree file.
        specified_format (str | None): User-specified format ('newick' or 'nexus').
    Returns:
        TreeFormat: Resolved format (TreeFormat.NEWICK or TreeFormat.NEXUS).
    Raises:
        typer.Abort: If the format cannot be determined and no format is specified.
        ValueError: If specified_format is not a TreeFormat value.
    """
    if specified_format:
        # Case-insensitive, like the --tree-format option.
        resolved_format = TreeFormat(specified_format.lower())
    else:
        _, ext = os.path.splitext(tree_path)
        ext_lower = ext.lower()
        if ext_lower in [".nwk", ".newick"]:
            resolved_format = TreeFormat.NEWICK
        elif ext_lower == ".nexus":
            resolved_format = TreeFormat.NEXUS
        else:
            log.error(
                f"Unknown tree format for file '{tree_path}'. Extension '{ext}' is not recognized."
            )
            log.error(
                "Please specify the format using --tree-format ('newick' or 'nexus')."
            )
            raise typer.Abort()

    log.debug(f"Resolved tree format for '{tree_path}': {resolved_format}")
    return resolved_format


def ensure_reference_is_first_in_alignment(
    reference_genome_path: str,
    alignment_path: str,
    output_alignment_path: str,
) -> str:
    """
    Ensures the reference genome is the first sequence in the alignment.

    faToVcf treats the first sequence in the alignment as the reference. If the
    reference genome is not already the first sequence, a corrected alignment is
    written to ``output_alignment_path`` with the reference genome prepended (and
    any existing record sharing the reference id removed to avoid duplicates), and
    that path is returned. If the reference is already first, the original
    alignment path is returned unchanged.

    Args:
        reference_genome_path (str): Path to the reference genome FASTA file.
        alignment_path (str): Path to the alignment FASTA file.
        output_alignment_path (str): Path to write the corrected alignment to if
            the reference genome needs to be added.
    Returns:
        str: Path to the alignment to use downstream (the original path if no
            change was needed, otherwise ``output_alignment_path``).
    Raises:
        typer.Abort: If the alignment is empty, or the reference genome length
            does not match the aligned sequence length.
    """
    try:
        ref = SeqIO.read(reference_genome_path, "fasta")
    except ValueError as e:
        # SeqIO.read raises ValueError if the file has zero or more than one record.
        log.error(
            f"Reference genome '{reference_genome_path}' must contain exactly one "
            f"sequence ({e})."
        )
        raise typer.Abort()
    records = list(SeqIO.parse(alignment_path, "fasta"))

    if not records:
        log.error(f"Alignment file '{alignment_path}' contains no sequences.")
        raise typer.Abort()

    if records[0].id == ref.id:
        log.debug(
            f"Reference genome '{ref.id}' is already the first sequence in the alignment."
        )
        return alignment_path

    log.warning(
        f"The first sequence in the alignment ('{records[0].id}') is not the "
        f"reference genome ('{ref.id}'). Prepending the reference genome to the alignment."
    )

    alignment_width = len(records[0].seq)
    if len(ref.seq) != alignment_width:
        log.error(
            f"Cannot add the reference genome to the alignment: the reference length "
            f"({len(ref.seq)}) does not match the aligned sequence length "
            f"({alignment_width}). faToVcf requires all sequences to be the same length. "
            f"Please provide a reference that is aligned to the same coordinates as the alignment."
        )
        raise typer.Abort()

    # Drop any existing record that shares the reference id to avoid duplicate
    # sample names, then place the reference genome first.
    corrected = [ref] + [rec for rec in records if rec.id != ref.id]
    SeqIO.write(corrected, output_alignment_path, "fasta")
    log.info(
        f"Wrote corrected alignment with reference genome '{ref.id}' as the first "
        f"sequence to {output_alignment_path}",
    )
    return output_alignment_path


def run_subprocess_command(
    cmd: list[str],
    success_message: str = "Successfully executed command.",
    error_message_prefix: str = "Error executing command",
) -> bool:
    """
    Runs a subprocess command and logs its progress and errors.

    The command's stdout and stderr are logged at DEBUG level (shown with --debug).
    Args:
        cmd (list[str]): Command to run as a list of strings.
        success_message (str): Message to print on successful execution.
        error_message_prefix (str): Prefix for error messages.
    Returns:
        bool: True if the command was executed successfully.
    Raises:
        typer.Abort: If the command fails or is not found.
    """
    log.debug(f"Running command: {' '.join(cmd)}")

    try:
        process_result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        if process_result.stdout:
            log.debug(f"{cmd[0]} stdout:\n{process_result.stdout}")
        if process_result.stderr:
            log.debug(f"{cmd[0]} stderr:\n{process_result.stderr}")
        if success_message:
            log.info(success_message)
        return True
    except FileNotFoundError:
        log.error(
            f"{error_message_prefix}: {cmd[0]} command not found. Please ensure it is installed and in your PATH."
        )
        raise typer.Abort()
    except PermissionError:
        log.error(
            f"{error_message_prefix}: {cmd[0]} is not executable. Please check its file permissions."
        )
        raise typer.Abort()
    except subprocess.CalledProcessError as e:
        log.error(f"{error_message_prefix} {cmd[0]}: {e}")
        if e.stdout:
            log.debug(f"{cmd[0]} stdout:\n{e.stdout}")
        if e.stderr:
            log.debug(f"{cmd[0]} stderr:\n{e.stderr}")
        raise typer.Abort()


def sortFun(x: str) -> int:
    """
    Sort function to extract the numeric position from a mutation string.
    This function is used to sort mutation strings based on their numeric position,
    ignoring the nucleotide identities. It extracts the numeric part of the mutation
    string, which is expected to be in the format 'nuc_position', where 'nuc' is a
    nucleotide identity and 'position' is a numeric value.
    Args:
        x (str): Mutation string in the format 'nuc_position'.
    Returns:
        int: The numeric position extracted from the mutation string.
    """
    match = re.search(r"\d+", x)
    if match is None:
        raise ValueError(f"Cannot extract a numeric position from mutation '{x}'")
    return int(match.group())
