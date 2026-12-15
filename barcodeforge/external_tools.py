"""Runs the external tools in the `barcode` pipeline: faToVcf, usher and matUtils.

Each run_* function names the files it writes in `workdir` and returns their paths.
If a tool fails, the run exits with its error (see `run_subprocess_command`).
`ensure_reference_is_first_in_alignment` prepares faToVcf's input.
"""

import logging
import os
import shlex
import signal
import subprocess

import typer
from Bio import SeqIO

log = logging.getLogger(__name__)

FAILED_OUTPUT_LINES = 20


def run_subprocess_command(
    cmd: list[str],
    error_message_prefix: str = "Error executing command",
) -> None:
    """
    Runs cmd, logging its output at DEBUG. If it fails without --debug, the error
    shows the last lines of its stderr (or stdout).
    Args:
        cmd (list[str]): Command to run as a list of strings.
        error_message_prefix (str): Prefix for error messages.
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
    ref = SeqIO.read(reference_genome_path, "fasta")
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


def check_references(
    barcode_reference_path: str, alignment_reference_path: str
) -> None:
    """Exits unless each reference file has one sequence and, if they're different
    files (--alignment-reference), neither has gaps and they're the same length.

    The tree's mutations are numbered on the alignment reference, and step 6
    compares the barcode reference with it position by position, so a position must
    be the same in both.
    """

    def read(path: str, kind: str):
        try:
            return SeqIO.read(path, "fasta")
        except ValueError as e:
            # SeqIO.read raises ValueError if the file has zero or more than one record.
            log.error(
                f"The {kind} reference '{path}' must contain exactly one sequence ({e})."
            )
            raise typer.Exit(1)

    barcode_ref = read(barcode_reference_path, "barcode")
    if alignment_reference_path == barcode_reference_path:
        return
    aln_ref = read(alignment_reference_path, "alignment")
    for kind, record in (("barcode", barcode_ref), ("alignment", aln_ref)):
        if "-" in str(record.seq):
            log.error(
                f"The {kind} reference '{record.id}' has gaps. Positions would differ "
                "between the two references."
            )
            raise typer.Exit(1)
    if len(barcode_ref) != len(aln_ref):
        log.error(
            f"The barcode reference '{barcode_ref.id}' is {len(barcode_ref)} long, "
            f"and the alignment reference '{aln_ref.id}' is {len(aln_ref)}. They "
            "must be the same length, numbered the same way."
        )
        raise typer.Exit(1)


def check_headers(alignment_path: str, reference_paths: set[str]) -> None:
    """Exits if two different sequences have the same header: two rows of the
    alignment, or a reference and the alignment's row with its header (gaps and case
    aside). The alignment reference is a row by now, so this includes both
    references having one header. Samples and the barcode reference are found by
    header, so the wrong sequence would be used.
    """

    def bases(record):
        return str(record.seq).replace("-", "").upper()

    references = [(path, SeqIO.read(path, "fasta")) for path in reference_paths]
    seen = set()
    for row in SeqIO.parse(alignment_path, "fasta"):
        if row.id in seen:
            log.error(f"The alignment has more than one sequence named '{row.id}'.")
            raise typer.Exit(1)
        seen.add(row.id)
        for path, ref in references:
            if ref.id == row.id and bases(ref) != bases(row):
                log.error(
                    f"The alignment's '{row.id}' and the one in {path} are different "
                    "sequences (gaps and case aside). Give them different headers."
                )
                raise typer.Exit(1)


def run_fatovcf(alignment_path: str, workdir: str) -> str:
    """Calls variants in the alignment against its first sequence. Returns the VCF."""
    vcf_path = os.path.join(workdir, "aligned.vcf")
    run_subprocess_command(
        ["faToVcf", alignment_path, vcf_path],
        error_message_prefix="Error running faToVcf",
    )
    return vcf_path


def run_usher(
    tree_path: str, vcf_path: str, workdir: str, threads: int, usher_args: str = ""
) -> str:
    """Places the VCF's samples on the Newick tree. Returns the mutation-annotated
    tree. `usher_args` is extra usher arguments, split like a shell command line."""
    tree_pb_path = os.path.join(workdir, "tree.pb")
    run_subprocess_command(
        ["usher", *shlex.split(usher_args)]
        + ["-t", tree_path]
        + ["-v", vcf_path]
        + ["-o", tree_pb_path]
        + ["-T", str(threads)],
        error_message_prefix="Error running USHER",
    )
    return tree_pb_path


def run_matutils_annotate(
    tree_pb_path: str, lineages_path: str, workdir: str, overlap: float, threads: int
) -> str:
    """Puts the lineages on the tree's nodes, replacing any it already has. Returns
    the annotated tree. `overlap` is matUtils annotate's --set-overlap."""
    annotated_pb_path = os.path.join(workdir, "annotated_tree.pb")
    run_subprocess_command(
        ["matUtils", "annotate"]
        + ["--clear-current"]
        + ["--set-overlap", str(overlap)]
        + ["-i", tree_pb_path]
        + ["-c", lineages_path]
        + ["-o", annotated_pb_path]
        + ["-T", str(threads)],
        error_message_prefix="Error running matUtils annotate",
    )
    return annotated_pb_path


def run_matutils_extract(
    tree_pb_path: str, workdir: str, threads: int, auspice_json_path: str
) -> tuple[str, str]:
    """Writes each lineage's and each sample's mutations from the tree's root, and
    the tree as Auspice JSON to `auspice_json_path`. Returns the lineage paths and
    the sample paths."""
    lineage_paths_path = os.path.join(workdir, "lineagePaths.txt")
    sample_paths_path = os.path.join(workdir, "samplePaths.txt")
    run_subprocess_command(
        ["matUtils", "extract"]
        + ["-i", tree_pb_path]
        + ["-C", lineage_paths_path]
        + ["-S", sample_paths_path]
        + ["-j", auspice_json_path]
        + ["-T", str(threads)],
        error_message_prefix="Error running matUtils extract",
    )
    return lineage_paths_path, sample_paths_path


def run_matutils_summary(tree_pb_path: str, workdir: str, threads: int) -> str:
    """Writes each sample's lineage in every set of lineage annotations on the tree
    (a header row, then one column per set). Returns that file."""
    sample_clades_path = os.path.join(workdir, "sample_clades.tsv")
    run_subprocess_command(
        ["matUtils", "summary"]
        + ["-i", tree_pb_path]
        + ["-C", sample_clades_path]
        + ["-T", str(threads)],
        error_message_prefix="Error running matUtils summary",
    )
    return sample_clades_path
