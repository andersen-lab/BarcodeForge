import logging
import subprocess

import pytest
import typer
from Bio import SeqIO

from barcodeforge.external_tools import (
    check_headers,
    check_references,
    ensure_reference_is_first_in_alignment,
    run_subprocess_command,
)


def _logged(caplog):
    """(level, message) of each record that was logged."""
    return [(r.levelname, r.getMessage()) for r in caplog.records]


@pytest.fixture
def subprocess_run(mocker):
    return mocker.patch("subprocess.run")


@pytest.mark.parametrize("stderr", ["some warnings", ""])
def test_run_subprocess_command_logs_output_at_debug(subprocess_run, caplog, stderr):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    subprocess_run.return_value = subprocess.CompletedProcess(
        args=["tool"], returncode=0, stdout="out", stderr=stderr
    )
    run_subprocess_command(["tool", "arg"])
    expected = [("DEBUG", "Running command: tool arg"), ("DEBUG", "tool stdout:\nout")]
    if stderr:  # empty stderr is skipped
        expected.append(("DEBUG", f"tool stderr:\n{stderr}"))
    assert _logged(caplog) == expected


THIRTY_LINES = "".join(f"line {i}\n" for i in range(1, 31))


@pytest.mark.parametrize(
    "returncode, stdout, stderr, message",
    [
        (1, "out", "err", "exited with status 1. Its last output:\n    err"),
        # Blank stderr: the end of stdout is shown instead.
        (
            2,
            THIRTY_LINES,
            "\n",
            "exited with status 2. Its last output (10 earlier lines not shown; "
            "--debug shows all):\n" + "\n".join(f"    line {i}" for i in range(11, 31)),
        ),
        (1, "", "", "exited with status 1."),
        (-9, "", "", "was killed by SIGKILL."),
    ],
)
def test_run_subprocess_command_failure(
    subprocess_run, caplog, returncode, stdout, stderr, message
):
    caplog.set_level(logging.INFO, logger="barcodeforge")
    subprocess_run.side_effect = subprocess.CalledProcessError(
        returncode=returncode, cmd=["tool"], output=stdout, stderr=stderr
    )
    with pytest.raises(typer.Exit):
        run_subprocess_command(["tool"], error_message_prefix="Error running tool")
    assert _logged(caplog) == [("ERROR", f"Error running tool: tool {message}")]


def test_run_subprocess_command_failure_debug(subprocess_run, caplog):
    # The full output is logged at DEBUG, so the error doesn't repeat its end.
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    subprocess_run.side_effect = subprocess.CalledProcessError(
        returncode=1, cmd=["tool"], output="out", stderr="err"
    )
    with pytest.raises(typer.Exit):
        run_subprocess_command(
            ["tool", "arg"], error_message_prefix="Error running tool"
        )
    assert _logged(caplog) == [
        ("DEBUG", "Running command: tool arg"),
        ("DEBUG", "tool stdout:\nout"),
        ("DEBUG", "tool stderr:\nerr"),
        ("ERROR", "Error running tool: tool exited with status 1."),
    ]


def test_run_subprocess_command_not_found(subprocess_run, caplog):
    subprocess_run.side_effect = FileNotFoundError
    with pytest.raises(typer.Exit):
        run_subprocess_command(["missing"], error_message_prefix="Error running tool")
    assert _logged(caplog) == [
        (
            "ERROR",
            (
                "Error running tool: missing command not found. Please ensure it is "
                "installed and in your PATH."
            ),
        )
    ]


def _write(path, text):
    path.write_text(text)
    return str(path)


def test_ensure_reference_first_keeps_alignment_when_already_first(tmp_path, caplog):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    ref = _write(tmp_path / "ref.fasta", ">ref\nACGT")
    aln = _write(tmp_path / "aln.fasta", ">ref\nACGT\n>seq1\nACGA")
    out = tmp_path / "out.fasta"
    assert ensure_reference_is_first_in_alignment(ref, aln, str(out)) == aln
    assert not out.exists()
    assert _logged(caplog) == [
        (
            "DEBUG",
            "Reference genome 'ref' is already the first sequence in the alignment.",
        )
    ]


@pytest.mark.parametrize(
    "alignment, ids, level",
    [
        (">seq1\nACGA\n>seq2\nACGC", ["ref", "seq1", "seq2"], "INFO"),
        # Present but not first: moved, not duplicated.
        (">seq1\nACGA\n>ref\nACGG", ["ref", "seq1"], "WARNING"),
    ],
)
def test_ensure_reference_first_puts_reference_first(
    tmp_path, caplog, alignment, ids, level
):
    caplog.set_level(logging.INFO, logger="barcodeforge")
    ref = _write(tmp_path / "ref.fasta", ">ref\nACGT")
    aln = _write(tmp_path / "aln.fasta", alignment)
    out = str(tmp_path / "out.fasta")
    assert ensure_reference_is_first_in_alignment(ref, aln, out) == out
    records = list(SeqIO.parse(out, "fasta"))
    assert [r.id for r in records] == ids
    assert str(records[0].seq) == "ACGT"
    assert [r.levelname for r in caplog.records] == [level]


@pytest.mark.parametrize(
    "reference, alignment, message",
    [
        (">ref\nACG", ">seq1\nACGA", "does not match"),
        (">ref\nACGT", "", "contains no sequences"),
    ],
)
def test_ensure_reference_first_exits_on_bad_input(
    tmp_path, caplog, reference, alignment, message
):
    ref = _write(tmp_path / "ref.fasta", reference)
    aln = _write(tmp_path / "aln.fasta", alignment)
    out = tmp_path / "out.fasta"
    with pytest.raises(typer.Exit):
        ensure_reference_is_first_in_alignment(ref, aln, str(out))
    assert not out.exists()
    assert message in caplog.text


def test_check_headers_allows_a_reference_row_with_gaps_or_lowercase(tmp_path):
    ref = _write(tmp_path / "ref.fasta", ">ref\nACT")
    other = _write(tmp_path / "other.fasta", ">other\nTTTT")
    aln = _write(tmp_path / "aln.fasta", ">ref\nac-t\n>seq1\nACGA")
    check_headers(aln, {ref, other})


@pytest.mark.parametrize(
    "alignment, reference, message",
    [
        (
            ">ref\nACGT\n>seq1\nACGA\n>seq1\nACGC",
            ">ref\nACGT",
            "The alignment has more than one sequence named 'seq1'.",
        ),
        (
            ">seq1\nACGA\n>ref\nACGT",
            ">ref\nACGG",
            "The alignment's 'ref' and the one in",
        ),
    ],
)
def test_check_headers_exits(tmp_path, caplog, alignment, reference, message):
    ref = _write(tmp_path / "ref.fasta", reference)
    aln = _write(tmp_path / "aln.fasta", alignment)
    with pytest.raises(typer.Exit):
        check_headers(aln, {ref})
    assert message in caplog.text


@pytest.mark.parametrize(
    "barcode_reference, alignment_reference",
    [
        ("AC-T", None),  # the same file: gaps are allowed, nothing is compared
        ("ACGT", "TCGA"),
    ],
)
def test_check_references(tmp_path, barcode_reference, alignment_reference):
    barcode = _write(tmp_path / "barcode.fasta", f">b\n{barcode_reference}")
    alignment = barcode
    if alignment_reference:
        alignment = _write(tmp_path / "alignment.fasta", f">a\n{alignment_reference}")
    check_references(barcode, alignment)


@pytest.mark.parametrize(
    "barcode_reference, alignment_reference, message",
    [
        ("ACGT", "ACG", "'b' is 4 long, and the alignment reference 'a' is 3."),
        ("AC-T", "ACGT", "The barcode reference 'b' has gaps."),
        ("ACGT", "AC-T", "The alignment reference 'a' has gaps."),
        ("ACGT\n>c\nACGT", "ACGT", "The barcode reference '"),
        ("ACGT", "ACGT\n>c\nACGT", "The alignment reference '"),
    ],
)
def test_check_references_exits(
    tmp_path, caplog, barcode_reference, alignment_reference, message
):
    barcode = _write(tmp_path / "barcode.fasta", f">b\n{barcode_reference}")
    alignment = _write(tmp_path / "alignment.fasta", f">a\n{alignment_reference}")
    with pytest.raises(typer.Exit):
        check_references(barcode, alignment)
    assert message in caplog.text
