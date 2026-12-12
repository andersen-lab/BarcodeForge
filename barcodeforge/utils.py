import logging
import os
import re
import sys
from collections.abc import Generator
from contextlib import contextmanager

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
