import io
import json
import logging
import sys
from pathlib import Path

import pandas as pd
import pytest
import typer.rich_utils
from Bio import SeqIO
from typer.testing import CliRunner

from barcodeforge import __version__
from barcodeforge.cli import ColorFormatter, app, setup_logging

INPUTS = ["--alignment", "alignment.fasta", "--lineages", "lineages.tsv"]
BARCODE = ["barcode", "reference.fasta", "tree.nwk", *INPUTS]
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
    """Writes the inputs named in BARCODE, and an alignment reference, to a temp dir
    and runs the test there."""
    monkeypatch.chdir(tmp_path)
    Path("reference.fasta").write_text(">ref_genome_id\nAGCTAGCTAGCTAGCT")
    Path("alignment.fasta").write_text(
        ">ref_genome_id\nAGCTAGCTAGCTAGCT\n>seq1\nAGCTAGCTAGCTAGCT\n"
        ">seq2\nAGCTAGCTAGCTCGCT\n>seq3\nAGCTAGCTAGCTAGGT"
    )
    Path("tree.nwk").write_text("((seq1:0.1,seq2:0.1):0.05,seq3:0.15);")
    # It has G at 16, where the reference has T.
    Path("alignment_reference.fasta").write_text(">aln_ref\nAGCTAGCTAGCTAGCG")
    Path("lineages.tsv").write_text(
        "clade\tsequences\nlineageA\tseq1,seq2\nlineageB\tseq3"
    )


# What matUtils extract writes, in its real formats (copied from a real run's
# lineagePaths.txt and samplePaths.txt). lineage_C sits at the root, with no mutations.
LINEAGE_PATHS = (
    "clade\troot_id\tfrom_tree_root\n"
    "lineageA\tnode_2\tA1T > C3G\n"
    "lineageB\tnode_3\tA1T > G6A,T8C\n"
    "lineage_C\tnode_1\t\n"
)
# The reference is a sample in the tree; reversing its path gives T1A and T7C.
REFERENCE_IN_TREE = (
    "seq1\tnode_1:A1T node_2:C3G \n"
    "seq2\tnode_1:A1T node_2:C3G seq2:A13C \n"
    "seq3\tnode_1:A1T node_3:G6A,T8C seq3:C15G \n"
    "ref_genome_id\tnode_1:A1T,C7T \n"
)
# The reference isn't a sample in the tree, so it's compared with the alignment
# reference.
REFERENCE_NOT_IN_TREE = (
    "seq1\tnode_1:G16T seq1:A9C \n"
    "seq2\tnode_1:G16T node_2:A13C \n"
    "seq3\tnode_1:G16T node_3:C15G \n"
)
# The barcode from LINEAGE_PATHS when nothing is added: with REFERENCE_NOT_IN_TREE
# and no alignment reference, the reference is compared with itself.
NO_ROOT_MUTATIONS_BARCODE = (
    ",A1T,C3G,G6A,T8C\n"
    "lineageA,1.0,1.0,0.0,0.0\n"
    "lineageB,1.0,0.0,1.0,1.0\n"
    "lineage-C,0.0,0.0,0.0,0.0\n"
)


def fake_tools(
    mocker,
    lineage_paths=LINEAGE_PATHS,
    sample_paths=REFERENCE_IN_TREE,
    sample_clades="sample\tannotation_1\nseq1\tlineageA\n",
):
    """Stands in for faToVcf, usher and matUtils, which all run through
    run_subprocess_command. matUtils summary and extract write their files, so every
    step after them runs for real. Returns the mock."""

    def run(cmd, error_message_prefix=""):
        if cmd[:2] == ["matUtils", "summary"]:
            Path(cmd[cmd.index("-C") + 1]).write_text(sample_clades)
        if cmd[:2] == ["matUtils", "extract"]:
            Path(cmd[cmd.index("-C") + 1]).write_text(lineage_paths)
            Path(cmd[cmd.index("-S") + 1]).write_text(sample_paths)
            Path(cmd[cmd.index("-j") + 1]).write_text("{}")

    return mocker.patch(
        "barcodeforge.external_tools.run_subprocess_command", side_effect=run
    )


def read_barcode(path):
    """The barcode as CSV, read the way Freyja reads it (and CI compares it)."""
    return pd.read_feather(path).set_index("index").rename_axis(None).to_csv()


@pytest.mark.parametrize(
    "args, exit_code, expected",
    [
        (["--version"], 0, f"barcodeforge version {__version__}"),
        (["--help"], 0, "--install-completion"),
        ([], 2, "extract-auspice-data"),  # no arguments: help
        (["barcode", "--help"], 0, "BARCODE_REFERENCE"),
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
    "options, threads, overlap, usher_args",
    [
        ([], "8", "0.0", []),
        (
            ["--prefix", "MYPREFIX", "--usher-args", "-U -l", "--threads", "4"]
            + ["--matutils-overlap", "0.5"],
            "4",
            "0.5",
            ["-U", "-l"],
        ),
    ],
)
def test_barcode_command_runs_each_tool(
    runner, files, mocker, options, threads, overlap, usher_args
):
    tools = fake_tools(mocker)
    result = runner.invoke(app, BARCODE + options, catch_exceptions=False)
    assert result.exit_code == 0, result.output

    w = WORKDIR
    commands = [c.args[0] for c in tools.call_args_list]
    assert commands == [
        ["faToVcf", "alignment.fasta", f"{w}/aligned.vcf"],
        ["usher", *usher_args, "-t", f"{w}/converted_tree.nwk", "-v"]
        + [f"{w}/aligned.vcf", "-o", f"{w}/tree.pb", "-T", threads],
        ["matUtils", "annotate", "--clear-current", "--set-overlap", overlap]
        + ["-i", f"{w}/tree.pb", "-c", "lineages.tsv"]
        + ["-o", f"{w}/annotated_tree.pb", "-T", threads],
        ["matUtils", "extract", "-i", f"{w}/annotated_tree.pb"]
        + ["-C", f"{w}/lineagePaths.txt", "-S", f"{w}/samplePaths.txt"]
        + ["-j", "auspice_tree.json", "-T", threads],
    ]


NEXUS_TREE = "#NEXUS\nBEGIN TREES;\n  TREE t1 = ((seq1,seq2),seq3);\nEND;\n"


@pytest.mark.parametrize(
    "tree, content, options",
    [
        ("tree.nwk", "((seq1,seq2),seq3);", []),
        ("tree.nexus", NEXUS_TREE, []),
        ("tree.txt", NEXUS_TREE, ["--tree-format", "nexus"]),
    ],
)
def test_barcode_command_gives_usher_a_newick_tree(
    runner, files, mocker, tree, content, options
):
    Path(tree).write_text(content)
    tools = fake_tools(mocker)
    result = runner.invoke(
        app,
        ["barcode", "reference.fasta", tree, *INPUTS, *options],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output
    usher = tools.call_args_list[1].args[0]
    newick = Path(usher[usher.index("-t") + 1])
    assert newick.read_text() == "((seq1,seq2),seq3);\n"


@pytest.mark.parametrize(
    "sample_paths, options, barcode_path, expected",
    [
        # T1A cancels A1T in lineageA and lineageB; every lineage gets T7C.
        (
            REFERENCE_IN_TREE,
            [],
            "barcode.feather",
            (
                ",T1A,C3G,G6A,T7C,T8C\n"
                "lineageA,0.0,1.0,0.0,1.0,0.0\n"
                "lineageB,0.0,0.0,1.0,1.0,1.0\n"
                "lineage-C,1.0,0.0,0.0,1.0,0.0\n"
            ),
        ),
        (
            REFERENCE_IN_TREE,
            ["--prefix", "RSVa"],
            "RSVa-barcode.feather",
            (
                ",T1A,C3G,G6A,T7C,T8C\n"
                "RSVa-lineageA,0.0,1.0,0.0,1.0,0.0\n"
                "RSVa-lineageB,0.0,0.0,1.0,1.0,1.0\n"
                "RSVa-lineage-C,1.0,0.0,0.0,1.0,0.0\n"
            ),
        ),
        (REFERENCE_NOT_IN_TREE, [], "barcode.feather", NO_ROOT_MUTATIONS_BARCODE),
        # Every lineage gets T16G, from the alignment reference.
        (
            REFERENCE_NOT_IN_TREE,
            ["--alignment-reference", "alignment_reference.fasta"],
            "barcode.feather",
            (
                ",A1T,C3G,G6A,T8C,T16G\n"
                "lineageA,1.0,1.0,0.0,0.0,1.0\n"
                "lineageB,1.0,0.0,1.0,1.0,1.0\n"
                "lineage-C,0.0,0.0,0.0,0.0,1.0\n"
            ),
        ),
    ],
)
def test_barcode_command_writes_barcode(
    runner, files, mocker, sample_paths, options, barcode_path, expected
):
    fake_tools(mocker, sample_paths=sample_paths)
    result = runner.invoke(app, BARCODE + options, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    assert read_barcode(barcode_path) == expected
    assert Path(barcode_path.replace(".feather", "_plot.pdf")).stat().st_size > 0


def test_barcode_command_output(runner, files, mocker):
    fake_tools(mocker)
    result = runner.invoke(
        app, ["--debug", *BARCODE, "--prefix", "RSVa"], catch_exceptions=False
    )
    assert result.exit_code == 0, result.output

    lines = result.output.splitlines()
    assert lines[0] == "[DEBUG] Debug mode is ON"
    assert lines[1].strip() == f"BarcodeForge {__version__}"
    assert any("Lineage prefix" in line and "RSVa" in line for line in lines)
    assert [line for line in lines if line.startswith("[INFO] Step ")] == [
        "[INFO] Step 1/7: Preparing the tree",
        "[INFO] Step 2/7: Calling variants from the alignment (faToVcf)",
        "[INFO] Step 3/7: Placing samples on the tree (usher)",
        "[INFO] Step 4/7: Annotating lineages on the tree (matUtils annotate)",
        "[INFO] Step 5/7: Extracting lineage paths (matUtils extract)",
        "[INFO] Step 6/7: Finding mutations between the barcode reference and the tree's root",
        "[INFO] Step 7/7: Building barcodes and plot",
    ]
    # Not the last line: matplotlib's warnings can follow it.
    assert (
        "[INFO] Done. Wrote RSVa-barcode.feather, RSVa-barcode_plot.pdf, "
        "auspice_tree.json"
    ) in lines


def test_barcode_command_without_mutations_skips_plot(runner, files, mocker):
    fake_tools(
        mocker,
        lineage_paths="clade\troot_id\tfrom_tree_root\nlineageA\tnode_1\t\n",
        sample_paths="ref_genome_id\t\n",
    )
    result = runner.invoke(app, BARCODE, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    assert read_barcode("barcode.feather") == '""\nlineageA\n'
    assert not Path("barcode_plot.pdf").exists()
    assert result.output.splitlines()[-1] == (
        "[INFO] Done. Wrote barcode.feather, auspice_tree.json"
    )


@pytest.mark.parametrize(
    "alignment",
    [
        # The reference isn't in the alignment.
        ">seq1\nAGCTAGCTAGCTAGCT\n>seq2\nAGCTAGCTAGCTCGCT\n>seq3\nAGCTAGCTAGCTAGGT",
        # The reference is in it twice, not first.
        (
            ">seq1\nAGCTAGCTAGCTAGCT\n>ref_genome_id\nAGCTAGCTAGCTAGCT\n"
            ">seq2\nAGCTAGCTAGCTCGCT\n>ref_genome_id\nAGCTAGCTAGCTAGCT\n"
            ">seq3\nAGCTAGCTAGCTAGGT"
        ),
    ],
)
def test_barcode_command_puts_reference_first(runner, files, mocker, alignment):
    Path("alignment.fasta").write_text(alignment)
    tools = fake_tools(mocker, sample_paths=REFERENCE_NOT_IN_TREE)
    result = runner.invoke(app, BARCODE, catch_exceptions=False)
    assert result.exit_code == 0, result.output

    # faToVcf gets a copy with the reference first, and only once.
    corrected = f"{WORKDIR}/alignment_with_reference.fasta"
    faToVcf = tools.call_args_list[0].args[0]
    assert faToVcf == ["faToVcf", corrected, f"{WORKDIR}/aligned.vcf"]
    ids = [r.id for r in SeqIO.parse(corrected, "fasta")]
    assert ids == ["ref_genome_id", "seq1", "seq2", "seq3"]
    # The same barcode as with the reference first.
    assert read_barcode("barcode.feather") == NO_ROOT_MUTATIONS_BARCODE


def test_barcode_command_with_alignment_reference(runner, files, mocker):
    # The alignment was made against ref_genome_id. The barcode is relative to
    # "other", which isn't in the tree.
    Path("other.fasta").write_text(">other\nTGCTAGCTAGCTAGCT")
    tools = fake_tools(mocker, sample_paths=REFERENCE_NOT_IN_TREE)
    args = ["barcode", "other.fasta", *BARCODE[2:]]
    result = runner.invoke(
        app,
        [*args, "--alignment-reference", "reference.fasta"],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output

    # faToVcf gets the alignment as it is: ref_genome_id is first, and "other"
    # isn't added.
    assert tools.call_args_list[0].args[0][1] == "alignment.fasta"
    # "other" is compared with ref_genome_id, which has A at 1.
    assert "Found 1 additional mutations to add to every lineage: T1A" in (
        result.output
    )
    assert read_barcode("barcode.feather") == (
        ",T1A,C3G,G6A,T8C\n"
        "lineageA,0.0,1.0,0.0,0.0\n"
        "lineageB,0.0,0.0,1.0,1.0\n"
        "lineage-C,1.0,0.0,0.0,0.0\n"
    )


@pytest.mark.parametrize(
    "alignment_reference, barcode_reference, message",
    [
        (
            ">aln_ref\nAGCT-GCTAGCTAGCT",
            ">other\nAGCTAGCTAGCTAGCT",
            "The alignment reference 'aln_ref' has gaps.",
        ),
        # Its row in the alignment has no gaps, but step 6 reads the file.
        (
            ">ref_genome_id\nAGCT-AGCTAGCTAGCT",
            ">other\nAGCTAGCTAGCTAGCT",
            "The alignment reference 'ref_genome_id' has gaps.",
        ),
        (
            ">ref_genome_id\nAGCTAGCTAGCTAGCT",
            ">other\nAGCT-GCTAGCTAGCT",
            "The barcode reference 'other' has gaps.",
        ),
        (
            ">ref_genome_id\nAGCTAGCTAGCTAGCT",
            ">other\nAGCTAGCTAGCTAGC",
            "The barcode reference 'other' is 15 long",
        ),
    ],
)
@pytest.mark.parametrize("tree", ["tree.nwk", "tree.pb"])
def test_barcode_command_rejects_bad_references(
    runner, files, mocker, tree, alignment_reference, barcode_reference, message
):
    Path("tree.pb").write_bytes(b"\x0a\x00")
    Path("aln_ref.fasta").write_text(alignment_reference)
    Path("other.fasta").write_text(barcode_reference)
    tools = fake_tools(mocker)
    args = ["barcode", "other.fasta", tree, *INPUTS]
    result = runner.invoke(app, [*args, "--alignment-reference", "aln_ref.fasta"])
    assert result.exit_code == 1
    assert f"[ERROR] {message}" in result.output
    # It stops before anything runs.
    tools.assert_not_called()
    assert not Path(WORKDIR).exists()


def test_barcode_command_rejects_references_with_one_header(runner, files, mocker):
    # The barcode reference would be taken for the alignment reference's tip.
    Path("other.fasta").write_text(">ref_genome_id\nTGCTAGCTAGCTAGCT")
    tools = fake_tools(mocker)
    args = ["barcode", "other.fasta", *BARCODE[2:]]
    result = runner.invoke(app, [*args, "--alignment-reference", "reference.fasta"])
    assert result.exit_code == 1
    assert (
        "[ERROR] The alignment's 'ref_genome_id' and the one in other.fasta are "
        "different sequences"
    ) in result.output
    tools.assert_not_called()


@pytest.mark.parametrize(
    "position, value, message",
    [
        (4, "missing.fasta", "Invalid value for '--alignment'"),
        (2, ".", "is a directory"),
    ],
)
def test_barcode_command_rejects_bad_paths(runner, files, position, value, message):
    args = BARCODE.copy()
    args[position] = value
    result = runner.invoke(app, args)
    assert result.exit_code == 2
    assert message in result.output


@pytest.mark.parametrize("missing", ["--alignment", "--lineages"])
@pytest.mark.parametrize("tree", ["tree.nwk", "tree.nexus"])
def test_barcode_command_needs_alignment_and_lineages(
    runner, files, mocker, missing, tree
):
    Path("tree.nexus").write_text(NEXUS_TREE)
    tools = fake_tools(mocker)
    i = INPUTS.index(missing)
    args = ["barcode", "reference.fasta", tree, *INPUTS[:i], *INPUTS[i + 2 :]]
    result = runner.invoke(app, args)
    assert result.exit_code == 2
    tree_format = tree.split(".")[1].replace("nwk", "newick")
    assert f"{missing} is required with a {tree_format} tree." in result.output
    tools.assert_not_called()


@pytest.mark.parametrize(
    "tree, options, message",
    [
        ("tree.txt", [], "[ERROR] Unknown tree format"),
        ("tree.nwk", ["--tree-format", "nexus"], "[ERROR] Could not read"),
    ],
)
def test_barcode_command_errors_exit_1(runner, files, mocker, tree, options, message):
    # Library errors exit 1 without "Aborted." (which typer.Abort printed).
    fake_tools(mocker)
    Path("tree.txt").write_text("(A,B);")
    result = runner.invoke(app, ["barcode", "reference.fasta", tree, *INPUTS, *options])
    assert result.exit_code == 1
    assert message in result.output
    assert "Aborted" not in result.output


MAT = ["barcode", "reference.fasta", "tree.pb"]


@pytest.fixture
def mat(files):
    """A mutation-annotated tree. The tools are faked, so it's never read."""
    Path("tree.pb").write_bytes(b"\x0a\x00")


@pytest.mark.parametrize(
    "options, step_4, commands",
    [
        # It uses its own lineage annotations.
        (
            [],
            "Checking the tree's lineage annotations (matUtils summary)",
            [
                ["matUtils", "summary", "-i", "tree.pb"]
                + ["-C", f"{WORKDIR}/sample_clades.tsv", "-T", "8"],
                ["matUtils", "extract", "-i", "tree.pb"],
            ],
        ),
        # --lineages replaces them.
        (
            ["--lineages", "lineages.tsv"],
            "Annotating lineages on the tree (matUtils annotate)",
            [
                ["matUtils", "annotate", "--clear-current", "--set-overlap", "0.0"]
                + ["-i", "tree.pb", "-c", "lineages.tsv"]
                + ["-o", f"{WORKDIR}/annotated_tree.pb", "-T", "8"],
                ["matUtils", "extract", "-i", f"{WORKDIR}/annotated_tree.pb"],
            ],
        ),
    ],
)
def test_barcode_command_with_a_mat(runner, mat, mocker, options, step_4, commands):
    tools = fake_tools(mocker, sample_paths=REFERENCE_NOT_IN_TREE)
    result = runner.invoke(app, MAT + options, catch_exceptions=False)
    assert result.exit_code == 0, result.output

    # No faToVcf or usher. extract is checked only up to its input.
    called = [c.args[0] for c in tools.call_args_list]
    assert [called[0], called[1][:4]] == commands
    assert [line for line in result.output.splitlines() if "Step " in line] == [
        f"[INFO] Step 4/7: {step_4}",
        "[INFO] Step 5/7: Extracting lineage paths (matUtils extract)",
        "[INFO] Step 6/7: Finding mutations between the barcode reference and the tree's root",
        "[INFO] Step 7/7: Building barcodes and plot",
    ]
    assert read_barcode("barcode.feather") == NO_ROOT_MUTATIONS_BARCODE


def test_barcode_command_with_a_mat_and_alignment_reference(runner, mat, mocker):
    fake_tools(mocker, sample_paths=REFERENCE_NOT_IN_TREE)
    result = runner.invoke(
        app,
        [*MAT, "--alignment-reference", "alignment_reference.fasta"],
        catch_exceptions=False,
    )
    assert result.exit_code == 0, result.output
    # Every lineage gets T16G, as on the Newick route.
    assert read_barcode("barcode.feather") == (
        ",A1T,C3G,G6A,T8C,T16G\n"
        "lineageA,1.0,1.0,0.0,0.0,1.0\n"
        "lineageB,1.0,0.0,1.0,1.0,1.0\n"
        "lineage-C,0.0,0.0,0.0,0.0,1.0\n"
    )


def test_barcode_command_with_a_mat_skips_unused_options(runner, mat, mocker):
    tools = fake_tools(mocker, sample_paths=REFERENCE_NOT_IN_TREE)
    options = ["--alignment", "alignment.fasta", "--usher-args", "-U"]
    options += ["--matutils-overlap", "0.5"]
    result = runner.invoke(app, MAT + options, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    for name in ["--alignment", "--usher-args"]:
        assert (
            f"[WARNING] {name} isn't used with a mutation-annotated tree. Skipping it."
        ) in result.output
    assert (
        "[WARNING] --matutils-overlap is only used with --lineages. Skipping it."
    ) in result.output
    assert [c.args[0][:2] for c in tools.call_args_list] == [
        ["matUtils", "summary"],
        ["matUtils", "extract"],
    ]


@pytest.mark.parametrize(
    "tool_kwargs, message",
    [
        (
            {"sample_clades": "sample\tannotation_1\tannotation_2\n"},
            "The tree has 2 sets of lineage annotations",
        ),
        (
            {"lineage_paths": "clade\troot_id\tfrom_tree_root\n"},
            "matUtils found no lineages on the tree.",
        ),
        # The tree's G1T doesn't start from the reference's A at 1: it was built on
        # another reference.
        (
            {"lineage_paths": "clade\troot_id\tfrom_tree_root\nL1\tnode_2\tG1T\n"},
            "The tree's mutations don't start from the barcode reference's bases",
        ),
    ],
)
def test_barcode_command_with_a_mat_exits(runner, mat, mocker, tool_kwargs, message):
    fake_tools(mocker, **{"sample_paths": REFERENCE_NOT_IN_TREE, **tool_kwargs})
    result = runner.invoke(app, MAT)
    assert result.exit_code == 1
    assert f"[ERROR] {message}" in result.output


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


@pytest.mark.parametrize(
    "debug, expected",
    [
        (False, "[INFO] info\n[ERROR] error\n"),
        (True, "[DEBUG] debug\n[INFO] info\n[ERROR] error\n"),
    ],
)
def test_setup_logging(capsys, debug, expected):
    root = logging.getLogger()
    # Stands in for a handler another library added.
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
