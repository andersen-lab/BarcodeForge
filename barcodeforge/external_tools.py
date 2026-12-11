"""Runs the external tools in the `barcode` pipeline: faToVcf, usher and matUtils.

Each function names the files it writes in `workdir` and returns their paths. If a
tool fails, the run exits with its error (see `run_subprocess_command`).
"""

import logging
import os
import shlex
import signal
import subprocess

import typer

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
    """Puts the lineages on the tree's nodes. Returns the annotated tree. `overlap`
    is matUtils annotate's --set-overlap."""
    annotated_pb_path = os.path.join(workdir, "annotated_tree.pb")
    run_subprocess_command(
        ["matUtils", "annotate"]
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
