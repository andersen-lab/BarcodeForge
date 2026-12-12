import io
import logging
import sys

import pytest
import typer
from Bio import SeqIO

from barcodeforge.utils import (
    ColorFormatter,
    ensure_reference_is_first_in_alignment,
    resolve_tree_format,
    setup_logging,
    sortFun,
)


def _logged(caplog):
    """(level, message) of each record that was logged."""
    return [(r.levelname, r.getMessage()) for r in caplog.records]


@pytest.mark.parametrize(
    "debug, expected",
    [
        (False, "[INFO] info\n[ERROR] error\n"),
        (True, "[DEBUG] debug\n[INFO] info\n[ERROR] error\n"),
    ],
)
def test_setup_logging(capsys, debug, expected):
    root = logging.getLogger()
    # Stands in for the handler ete4 adds when it is imported.
    other = logging.StreamHandler()
    root.addHandler(other)
    try:
        before = (root.handlers[:], root.level, logging.getLogger("barcodeforge").level)
        with setup_logging(debug):
            assert other not in root.handlers
            log = logging.getLogger("barcodeforge.test")
            log.debug("debug")
            log.info("info")
            log.error("error")
            logging.getLogger("other_library").info("hidden below WARNING")
        after = (root.handlers[:], root.level, logging.getLogger("barcodeforge").level)
    finally:
        root.removeHandler(other)
    assert capsys.readouterr().out == expected
    assert after == before


def test_color_formatter():
    formatter = ColorFormatter("[%(levelname)s] %(message)s")

    def show(level, message, **extra):
        record = logging.LogRecord("bf", level, __file__, 1, message, None, None)
        record.__dict__.update(extra)  # what log.info(..., extra=...) does
        return formatter.format(record)

    assert show(logging.DEBUG, "detail") == "[DEBUG] detail"
    assert show(logging.INFO, "plain") == "[INFO] plain"
    assert show(logging.INFO, "step", color="cyan") == typer.style(
        "[INFO] step", fg="cyan"
    )
    assert show(logging.WARNING, "careful") == typer.style(
        "[WARNING] careful", fg="yellow"
    )
    assert show(logging.ERROR, "failed") == typer.style("[ERROR] failed", fg="red")


class _FakeTerminal(io.StringIO):
    def isatty(self):
        return True


@pytest.mark.parametrize(
    "stream, no_color, coloured",
    [
        (_FakeTerminal, None, True),
        (_FakeTerminal, "1", False),
        (io.StringIO, None, False),  # piped or redirected
    ],
)
def test_setup_logging_colours_only_on_a_terminal(
    monkeypatch, stream, no_color, coloured
):
    out = stream()
    monkeypatch.setattr(sys, "stdout", out)
    if no_color is None:
        monkeypatch.delenv("NO_COLOR", raising=False)
    else:
        monkeypatch.setenv("NO_COLOR", no_color)
    with setup_logging(debug=False):
        logging.getLogger("barcodeforge.test").warning("careful")
    assert ("\x1b[" in out.getvalue()) is coloured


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


def test_sortFun():
    assert sortFun("A123B") == 123


@pytest.mark.parametrize(
    "path, specified, expected",
    [
        ("any.tree", "newick", "newick"),
        ("any.tree", "Nexus", "nexus"),  # case-insensitive
        ("test.nwk", None, "newick"),
        ("test.newick", None, "newick"),
        ("test.nexus", None, "nexus"),
    ],
)
def test_resolve_tree_format(path, specified, expected):
    assert resolve_tree_format(path, specified) == expected


def test_resolve_tree_format_unknown_extension():
    with pytest.raises(typer.Exit):
        resolve_tree_format("test.txt", None)
