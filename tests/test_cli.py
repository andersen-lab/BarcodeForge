import json
from pathlib import Path

import pandas as pd
import pytest
import typer.rich_utils
from Bio import SeqIO
from typer.testing import CliRunner

from barcodeforge import __version__
from barcodeforge.cli import app

BARCODE = ["barcode", "reference.fasta", "alignment.fasta", "tree.nwk", "lineages.tsv"]
WORKDIR = "barcodeforge_workdir"


@pytest.fixture
def runner(monkeypatch):
    # Typer styles its output as if for a terminal when GITHUB_ACTIONS (or FORCE_COLOR)
    # is set, and the ANSI codes split strings such as "--install-completion". Typer
    # reads those variables once, at import, so the setting is switched off directly.
    monkeypatch.setattr(typer.rich_utils, "FORCE_TERMINAL", None)
    # A wide terminal, so Rich doesn't wrap help and error text mid-phrase.
    return CliRunner(env={"COLUMNS": "200"})


@pytest.fixture
def files(tmp_path, monkeypatch):
    """Writes the inputs named in BARCODE to a temp dir and runs the test there."""
    monkeypatch.chdir(tmp_path)
    Path("reference.fasta").write_text(">ref_genome_id\nAGCTAGCTAGCTAGCT")
    Path("alignment.fasta").write_text(
        ">ref_genome_id\nAGCTAGCTAGCTAGCT\n>seq1\nAGCTAGCTAGCTAGCT\n"
        ">seq2\nAGCTAGCTAGCTCGCT\n>seq3\nAGCTAGCTAGCTAGGT"
    )
    Path("tree.nwk").write_text("((seq1:0.1,seq2:0.1):0.05,seq3:0.15);")
    Path("lineages.tsv").write_text(
        "clade\tsequences\nlineageA\tseq1,seq2\nlineageB\tseq3"
    )


def patch_pipeline(mocker):
    """Replaces every step of `barcode` with a mock; returns them by name."""
    names = (
        "convert_nexus_to_newick",
        "process_and_reroot_lineages",
        "create_barcodes_from_lineage_paths",
        "create_barcode_plot",
    )
    mocks = {name: mocker.patch(f"barcodeforge.cli.{name}") for name in names}
    # faToVcf, usher and matUtils all run through this.
    mocks["run_subprocess_command"] = mocker.patch(
        "barcodeforge.external_tools.run_subprocess_command"
    )
    return mocks


@pytest.mark.parametrize(
    "args, exit_code, expected",
    [
        (["--version"], 0, f"barcodeforge version {__version__}"),
        (["--help"], 0, "--install-completion"),
        ([], 2, "extract-auspice-data"),  # no arguments: help
        (["barcode", "--help"], 0, "REFERENCE_GENOME"),
    ],
)
def test_version_and_help(runner, args, exit_code, expected):
    result = runner.invoke(app, args)
    assert result.exit_code == exit_code
    assert expected in result.output


def test_version_skipped_during_shell_completion(runner):
    # Completing after `--version` must not print the version into the completion
    # script, which the shell evaluates.
    result = runner.invoke(
        app,
        [],
        prog_name="barcodeforge",
        env={
            "_BARCODEFORGE_COMPLETE": "complete_zsh",
            "_TYPER_COMPLETE_ARGS": "barcodeforge --version ",
        },
    )
    assert result.exit_code == 0
    assert "barcodeforge version" not in result.output
    assert "extract-auspice-data" in result.output


@pytest.mark.parametrize(
    "options, tree_format, threads, overlap, usher_args, prefix",
    [
        ([], "newick", "8", "0.0", [], ""),
        (["--tree-format", "nexus"], "nexus", "8", "0.0", [], ""),
        (
            ["--prefix", "MYPREFIX", "--usher-args", "-U -l", "--threads", "4"]
            + ["--matutils-overlap", "0.5"],
            "newick",
            "4",
            "0.5",
            ["-U", "-l"],
            "MYPREFIX",
        ),
    ],
)
def test_barcode_command_runs_each_step(
    runner, files, mocker, options, tree_format, threads, overlap, usher_args, prefix
):
    mocks = patch_pipeline(mocker)
    result = runner.invoke(app, BARCODE + options, catch_exceptions=False)
    assert result.exit_code == 0, result.output

    w = WORKDIR
    mocks["convert_nexus_to_newick"].assert_called_once_with(
        input_file="tree.nwk",
        output_file=f"{w}/converted_tree.nwk",
        input_format=tree_format,
    )
    commands = [c.args[0] for c in mocks["run_subprocess_command"].call_args_list]
    assert commands == [
        ["faToVcf", "alignment.fasta", f"{w}/aligned.vcf"],
        ["usher", *usher_args, "-t", f"{w}/converted_tree.nwk", "-v"]
        + [f"{w}/aligned.vcf", "-o", f"{w}/tree.pb", "-T", threads],
        ["matUtils", "annotate", "--set-overlap", overlap, "-i", f"{w}/tree.pb"]
        + ["-c", "lineages.tsv", "-o", f"{w}/annotated_tree.pb", "-T", threads],
        ["matUtils", "extract", "-i", f"{w}/annotated_tree.pb"]
        + ["-C", f"{w}/lineagePaths.txt", "-S", f"{w}/samplePaths.txt"]
        + ["-j", "auspice_tree.json", "-T", threads],
    ]
    mocks["process_and_reroot_lineages"].assert_called_once_with(
        sample_muts_path=f"{w}/samplePaths.txt",
        reference_fasta_path="reference.fasta",
        sequences_fasta_path="alignment.fasta",
        input_lineage_paths_path=f"{w}/lineagePaths.txt",
        output_additional_muts_path=f"{w}/additional_mutations.tsv",
        output_rerooted_lineage_paths_path=f"{w}/rerooted_lineage_paths.txt",
    )
    base = f"{prefix}-barcode" if prefix else "barcode"
    mocks["create_barcodes_from_lineage_paths"].assert_called_once_with(
        input_file_path=f"{w}/rerooted_lineage_paths.txt",
        output_file_path=f"{base}.feather",
        prefix=prefix,
    )
    mocks["create_barcode_plot"].assert_called_once_with(
        input_file_path=f"{base}.feather",
        chunk_size=100,
        output_file_path=f"{base}_plot.pdf",
    )


def test_barcode_command_output(runner, files, mocker):
    mocks = patch_pipeline(mocker)
    mocks["create_barcode_plot"].return_value = False  # nothing to plot
    result = runner.invoke(
        app, ["--debug", *BARCODE, "--prefix", "RSVa"], catch_exceptions=False
    )
    assert result.exit_code == 0, result.output

    lines = result.output.splitlines()
    assert lines[0] == "[DEBUG] Debug mode is ON"
    assert lines[1].strip() == f"BarcodeForge {__version__}"
    assert any("Lineage prefix" in line and "RSVa" in line for line in lines)
    assert [line for line in lines if line.startswith("[INFO] Step ")] == [
        "[INFO] Step 1/7: Calling variants from the alignment (faToVcf)",
        "[INFO] Step 2/7: Preparing the tree",
        "[INFO] Step 3/7: Placing samples on the tree (usher)",
        "[INFO] Step 4/7: Annotating lineages on the tree (matUtils annotate)",
        "[INFO] Step 5/7: Extracting lineage paths (matUtils extract)",
        "[INFO] Step 6/7: Rerooting lineage paths",
        "[INFO] Step 7/7: Building barcodes and plot",
    ]
    assert lines[-1] == "[INFO] Done. Wrote RSVa-barcode.feather, auspice_tree.json"


def test_barcode_command_puts_reference_first(runner, files, mocker):
    Path("alignment.fasta").write_text(
        ">seq1\nAGCTAGCTAGCTAGCT\n>seq2\nAGCTAGCTAGCTCGCT\n>seq3\nAGCTAGCTAGCTAGGT"
    )
    mocks = patch_pipeline(mocker)
    result = runner.invoke(app, BARCODE, catch_exceptions=False)
    assert result.exit_code == 0, result.output

    # faToVcf and rerooting use the corrected copy, not the input.
    corrected = f"{WORKDIR}/alignment_with_reference.fasta"
    faToVcf = mocks["run_subprocess_command"].call_args_list[0].args[0]
    assert faToVcf == ["faToVcf", corrected, f"{WORKDIR}/aligned.vcf"]
    reroot = mocks["process_and_reroot_lineages"].call_args.kwargs
    assert reroot["sequences_fasta_path"] == corrected
    ids = [r.id for r in SeqIO.parse(corrected, "fasta")]
    assert ids == ["ref_genome_id", "seq1", "seq2", "seq3"]


@pytest.mark.parametrize(
    "position, value, message",
    [
        (2, "missing.fasta", "Invalid value for 'ALIGNMENT'"),
        (3, ".", "is a directory"),
    ],
)
def test_barcode_command_rejects_bad_paths(runner, files, position, value, message):
    args = BARCODE.copy()
    args[position] = value
    result = runner.invoke(app, args)
    assert result.exit_code == 2
    assert message in result.output


@pytest.mark.parametrize(
    "tree, options, message",
    [
        ("tree.txt", [], "[ERROR] Unknown tree format"),
        ("tree.nwk", ["--tree-format", "nexus"], "[ERROR] Could not read"),
    ],
)
def test_barcode_command_errors_exit_1(runner, files, mocker, tree, options, message):
    # Library errors exit 1 without "Aborted." (which typer.Abort printed).
    mocker.patch("barcodeforge.external_tools.run_subprocess_command")
    Path("tree.txt").write_text("(A,B);")
    result = runner.invoke(app, [*BARCODE[:3], tree, BARCODE[4], *options])
    assert result.exit_code == 1
    assert message in result.output
    assert "Aborted" not in result.output


def test_extract_auspice_data_command(runner, tmp_path):
    node = {"name": "root", "node_attrs": {"div": 0.0, "country": {"value": "USA"}}}
    node["children"] = [
        {"name": "A", "node_attrs": {"div": 0.1, "country": {"value": "USA"}}},
        {"name": "B", "node_attrs": {"div": 0.2, "country": {"value": "CAN"}}},
    ]
    json_path = tmp_path / "tree.json"
    json_path.write_text(json.dumps({"meta": {}, "tree": node}))
    meta_out = tmp_path / "meta.tsv"
    tree_out = tmp_path / "tree.nwk"

    # The flags keep their underscores: Freyja-process-barcodes uses these names.
    result = runner.invoke(
        app,
        ["extract-auspice-data", str(json_path)]
        + ["--output_metadata_path", str(meta_out), "--output_tree_path", str(tree_out)]
        + ["--include_internal_nodes", "--attributes", "country"],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output
    assert tree_out.exists()
    df = pd.read_csv(meta_out, sep="\t")
    assert list(df["name"]) == ["root", "A", "B"]
    assert list(df.columns) == ["name", "country"]
