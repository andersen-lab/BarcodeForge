import logging
import subprocess
from pathlib import Path
from unittest.mock import patch

import pytest
import typer
from Bio import SeqIO

from barcodeforge.utils import (
    ensure_reference_is_first_in_alignment,
    resolve_tree_format,
    run_subprocess_command,
    setup_logging,
    sortFun,
)


def _logged(caplog):
    """(level, message) of each record that was logged."""
    return [(r.levelname, r.getMessage()) for r in caplog.records]


def test_setup_logging_prints_level_and_message(capsys):
    with setup_logging(debug=False):
        log = logging.getLogger("barcodeforge.test")
        log.debug("hidden without --debug")
        log.info("header")
        log.error("failed")
        logging.getLogger("other_library").info("hidden: other libraries need WARNING")
    assert capsys.readouterr().out == "[INFO] header\n[ERROR] failed\n"


def test_setup_logging_debug_shows_debug_messages(capsys):
    with setup_logging(debug=True):
        logging.getLogger("barcodeforge.test").debug("shown")
        logging.getLogger("other_library").debug("hidden")
    assert capsys.readouterr().out == "[DEBUG] shown\n"


def test_setup_logging_replaces_handlers_and_restores_them(capsys):
    root = logging.getLogger()
    # Stands in for the handler ete4 adds when it is imported.
    other = logging.StreamHandler()
    root.addHandler(other)
    try:
        before = (root.handlers[:], root.level, logging.getLogger("barcodeforge").level)
        with setup_logging(debug=False):
            assert other not in root.handlers
            logging.getLogger("barcodeforge.test").info("once")
        after = (root.handlers[:], root.level, logging.getLogger("barcodeforge").level)
    finally:
        root.removeHandler(other)
    assert capsys.readouterr().out == "[INFO] once\n"
    assert after == before


def _write_fasta(path, content):
    with open(path, "w") as f:
        f.write(content)
    return str(path)


def test_ensure_reference_first_already_first(tmp_path):
    ref = _write_fasta(tmp_path / "ref.fasta", ">ref\nACGT")
    aln = _write_fasta(tmp_path / "aln.fasta", ">ref\nACGT\n>seq1\nACGA")
    out = str(tmp_path / "out.fasta")
    # Reference already first: returns the original path and writes nothing.
    result = ensure_reference_is_first_in_alignment(ref, aln, out)
    assert result == aln
    assert not Path(out).exists()


def test_ensure_reference_first_prepends_when_absent(tmp_path):
    ref = _write_fasta(tmp_path / "ref.fasta", ">ref\nACGT")
    aln = _write_fasta(tmp_path / "aln.fasta", ">seq1\nACGA\n>seq2\nACGC")
    out = str(tmp_path / "out.fasta")
    result = ensure_reference_is_first_in_alignment(ref, aln, out)
    assert result == out
    records = list(SeqIO.parse(out, "fasta"))
    assert [r.id for r in records] == ["ref", "seq1", "seq2"]
    assert str(records[0].seq) == "ACGT"


def test_ensure_reference_first_dedupes_existing_reference(tmp_path):
    ref = _write_fasta(tmp_path / "ref.fasta", ">ref\nACGT")
    # Reference present but not first; should be moved to the front, not duplicated.
    aln = _write_fasta(tmp_path / "aln.fasta", ">seq1\nACGA\n>ref\nACGT")
    out = str(tmp_path / "out.fasta")
    result = ensure_reference_is_first_in_alignment(ref, aln, out)
    assert result == out
    records = list(SeqIO.parse(out, "fasta"))
    assert [r.id for r in records] == ["ref", "seq1"]


def test_ensure_reference_first_length_mismatch_aborts(tmp_path, caplog):
    ref = _write_fasta(tmp_path / "ref.fasta", ">ref\nACG")
    aln = _write_fasta(tmp_path / "aln.fasta", ">seq1\nACGA\n>seq2\nACGC")
    out = str(tmp_path / "out.fasta")
    with pytest.raises(typer.Abort):
        ensure_reference_is_first_in_alignment(ref, aln, out)
    assert not Path(out).exists()
    assert "does not match" in caplog.text


def test_ensure_reference_first_empty_alignment_aborts(tmp_path):
    ref = _write_fasta(tmp_path / "ref.fasta", ">ref\nACGT")
    aln = _write_fasta(tmp_path / "aln.fasta", "")
    out = str(tmp_path / "out.fasta")
    with pytest.raises(typer.Abort):
        ensure_reference_is_first_in_alignment(ref, aln, out)


def test_ensure_reference_first_debug_output(tmp_path, caplog):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    ref = _write_fasta(tmp_path / "ref.fasta", ">ref\nACGT")
    aln = _write_fasta(tmp_path / "aln.fasta", ">ref\nACGT\n>seq1\nACGA")
    out = str(tmp_path / "out.fasta")
    ensure_reference_is_first_in_alignment(ref, aln, out)
    assert (
        "DEBUG",
        "Reference genome 'ref' is already the first sequence in the alignment.",
    ) in _logged(caplog)


def test_sortFun():
    assert sortFun("A123B") == 123
    assert sortFun("C456D") == 456
    assert sortFun("G789E") == 789


def test_resolve_tree_format_specified_newick():
    assert resolve_tree_format("any.tree", "newick") == "newick"


def test_resolve_tree_format_specified_nexus():
    assert resolve_tree_format("any.tree", "nexus") == "nexus"


def test_resolve_tree_format_specified_is_case_insensitive():
    assert resolve_tree_format("any.tree", "Newick") == "newick"


def test_resolve_tree_format_infer_nwk():
    assert resolve_tree_format("test.nwk", None) == "newick"


def test_resolve_tree_format_infer_newick():
    assert resolve_tree_format("test.newick", None) == "newick"


def test_resolve_tree_format_infer_nexus():
    assert resolve_tree_format("test.nexus", None) == "nexus"


def test_resolve_tree_format_unknown_extension():
    with pytest.raises(typer.Abort):
        resolve_tree_format("test.txt", None)


def test_resolve_tree_format_debug_output(caplog):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    resolve_tree_format("some.nwk", None)
    assert ("DEBUG", "Resolved tree format for 'some.nwk': newick") in _logged(caplog)


@patch("subprocess.run")
def test_run_subprocess_command_success(mock_subproc_run, caplog):
    caplog.set_level(logging.INFO, logger="barcodeforge")
    mock_subproc_run.return_value = subprocess.CompletedProcess(
        args=["test_cmd"], returncode=0, stdout="Success output", stderr=""
    )
    result = run_subprocess_command(
        ["test_cmd"],
        success_message="Command executed successfully",
    )
    assert result is True
    assert _logged(caplog) == [("INFO", "Command executed successfully")]


@patch("subprocess.run")
def test_run_subprocess_command_failure_called_process_error(mock_subproc_run, caplog):
    caplog.set_level(logging.INFO, logger="barcodeforge")
    mock_subproc_run.side_effect = subprocess.CalledProcessError(
        returncode=1, cmd=["fail_cmd_cpe"], output="out", stderr="Error output cpe"
    )
    with pytest.raises(typer.Abort):
        run_subprocess_command(
            ["fail_cmd_cpe"],
            error_message_prefix="Test error CPE",
        )

    assert _logged(caplog) == [
        (
            "ERROR",
            "Test error CPE fail_cmd_cpe: Command '['fail_cmd_cpe']' returned non-zero exit status 1.",
        )
    ]


@patch("subprocess.run")
def test_run_subprocess_command_file_not_found(mock_subproc_run, caplog):
    caplog.set_level(logging.INFO, logger="barcodeforge")
    mock_subproc_run.side_effect = FileNotFoundError("Command not found")
    with pytest.raises(typer.Abort):
        run_subprocess_command(
            ["non_existent_cmd"],
            error_message_prefix="FNF error",
        )

    assert _logged(caplog) == [
        (
            "ERROR",
            "FNF error: non_existent_cmd command not found. Please ensure it is installed and in your PATH.",
        )
    ]


@patch("subprocess.run")
def test_run_subprocess_command_success_debug(mock_subproc_run, caplog):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    mock_subproc_run.return_value = subprocess.CompletedProcess(
        args=["debug_cmd_success"],
        returncode=0,
        stdout="Debug success output",
        stderr="Debug success stderr",
    )
    result = run_subprocess_command(
        ["debug_cmd_success", "arg1"],
        success_message="Debug success",
    )
    assert result is True
    assert _logged(caplog) == [
        ("DEBUG", "Running command: debug_cmd_success arg1"),
        ("DEBUG", "debug_cmd_success stdout:\nDebug success output"),
        ("DEBUG", "debug_cmd_success stderr:\nDebug success stderr"),
        ("INFO", "Debug success"),
    ]


@patch("subprocess.run")
def test_run_subprocess_command_success_debug_empty_stderr(mock_subproc_run, caplog):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    mock_subproc_run.return_value = subprocess.CompletedProcess(
        args=["debug_cmd_success_no_stderr"],
        returncode=0,
        stdout="Debug success output",
        stderr="",
    )
    result = run_subprocess_command(
        ["debug_cmd_success_no_stderr"],
        success_message="Debug success no stderr",
    )
    assert result is True
    # No stderr record: empty stderr is skipped.
    assert _logged(caplog) == [
        ("DEBUG", "Running command: debug_cmd_success_no_stderr"),
        ("DEBUG", "debug_cmd_success_no_stderr stdout:\nDebug success output"),
        ("INFO", "Debug success no stderr"),
    ]


@patch("subprocess.run")
def test_run_subprocess_command_failure_debug(mock_subproc_run, caplog):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    cmd_list = ["debug_cmd_fail", "arg_fail"]
    mock_subproc_run.side_effect = subprocess.CalledProcessError(
        returncode=1,
        cmd=cmd_list,
        output="Debug fail stdout",
        stderr="Debug fail stderr",
    )
    with pytest.raises(typer.Abort):
        run_subprocess_command(cmd_list, error_message_prefix="Debug fail error")

    assert _logged(caplog) == [
        ("DEBUG", f"Running command: {' '.join(cmd_list)}"),
        (
            "ERROR",
            f"Debug fail error {cmd_list[0]}: Command '{cmd_list}' returned non-zero exit status 1.",
        ),
        ("DEBUG", f"{cmd_list[0]} stdout:\nDebug fail stdout"),
        ("DEBUG", f"{cmd_list[0]} stderr:\nDebug fail stderr"),
    ]
