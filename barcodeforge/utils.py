import logging
import os
import re
import shlex
import signal
import subprocess
import sys
from collections.abc import Generator
from contextlib import contextmanager
from enum import StrEnum

import typer
from Bio import SeqIO

log = logging.getLogger(__name__)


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

    Replaces the root handlers because ete4 adds one on import, which would print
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
        typer.Exit: If the format cannot be determined and no format is specified.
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
            raise typer.Exit(1)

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
        typer.Exit: If the alignment is empty, or the reference genome length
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
        raise typer.Exit(1)
    records = list(SeqIO.parse(alignment_path, "fasta"))

    if not records:
        log.error(f"Alignment file '{alignment_path}' contains no sequences.")
        raise typer.Exit(1)

    if records[0].id == ref.id:
        log.debug(
            f"Reference genome '{ref.id}' is already the first sequence in the alignment."
        )
        return alignment_path

    alignment_width = len(records[0].seq)
    if len(ref.seq) != alignment_width:
        log.error(
            f"Cannot add the reference genome '{ref.id}' to the alignment: its length "
            f"({len(ref.seq)}) does not match the aligned sequence length "
            f"({alignment_width}). faToVcf requires all sequences to be the same length. "
            f"Please provide a reference that is aligned to the same coordinates as the alignment."
        )
        raise typer.Exit(1)

    # A record with the reference's id is dropped, so the id isn't there twice.
    others = [rec for rec in records if rec.id != ref.id]
    SeqIO.write([ref] + others, output_alignment_path, "fasta")
    if len(others) < len(records):
        log.warning(
            f"Moved '{ref.id}' to the start of a copy of the alignment (faToVcf "
            "needs it first), with its sequence taken from the reference genome "
            f"file: {output_alignment_path}"
        )
    else:
        log.info(
            "Added the reference genome as the first sequence of a copy of the "
            f"alignment (faToVcf needs it first): {output_alignment_path}"
        )
    return output_alignment_path


FAILED_OUTPUT_LINES = 20


def run_subprocess_command(
    cmd: list[str],
    error_message_prefix: str = "Error executing command",
) -> bool:
    """
    Runs cmd, logging its output at DEBUG. If it fails without --debug, the error
    shows the last lines of its stderr (or stdout).
    Args:
        cmd (list[str]): Command to run as a list of strings.
        error_message_prefix (str): Prefix for error messages.
    Returns:
        bool: True if the command was executed successfully.
    Raises:
        typer.Exit: If the command fails or is not found.
    """
    log.debug(f"Running command: {shlex.join(cmd)}")

    try:
        process_result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        if process_result.stdout:
            log.debug(f"{cmd[0]} stdout:\n{process_result.stdout}")
        if process_result.stderr:
            log.debug(f"{cmd[0]} stderr:\n{process_result.stderr}")
        return True
    except FileNotFoundError:
        log.error(
            f"{error_message_prefix}: {cmd[0]} command not found. Please ensure it is installed and in your PATH."
        )
        raise typer.Exit(1)
    except PermissionError:
        log.error(
            f"{error_message_prefix}: {cmd[0]} is not executable. Please check its file permissions."
        )
        raise typer.Exit(1)
    except subprocess.CalledProcessError as e:
        if e.stdout:
            log.debug(f"{cmd[0]} stdout:\n{e.stdout}")
        if e.stderr:
            log.debug(f"{cmd[0]} stderr:\n{e.stderr}")
        if e.returncode < 0:
            try:
                status = f"was killed by {signal.Signals(-e.returncode).name}"
            except ValueError:  # not in the enum, e.g. Linux real-time signals
                status = f"was killed by signal {-e.returncode}"
        else:
            status = f"exited with status {e.returncode}"
        message = f"{error_message_prefix}: {cmd[0]} {status}."
        # The cause is usually at the end (tools print progress, then the error).
        output = ((e.stderr or "").rstrip() or (e.stdout or "").rstrip()).splitlines()
        if output and not log.isEnabledFor(logging.DEBUG):
            message += " Its last output"
            hidden = len(output) - FAILED_OUTPUT_LINES
            if hidden > 0:
                message += f" ({hidden} earlier lines not shown; --debug shows all)"
            last_lines = output[-FAILED_OUTPUT_LINES:]
            message += ":\n" + "\n".join(f"    {line}" for line in last_lines)
        log.error(message)
        raise typer.Exit(1)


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
