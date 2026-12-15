from pathlib import Path

import pytest
import typer

from barcodeforge.mat import check_one_annotation_set, check_paths_start_from_reference

# The tree's reference here is ACGTACGTAC; each path's first mutation at a position
# starts from its base, and a later one (A2C after C2A) from the base the one before
# it left.
PATHS = "clade\troot_id\tfrom_tree_root\nL1\tn1\tC2A > A2C,G3T\nL2\tn2\t\n"


@pytest.fixture
def inputs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    Path("lineagePaths.txt").write_text(PATHS)
    Path("reference.fasta").write_text(">ref\nACGTACGTAC\n")


@pytest.mark.parametrize("reference", ["ACGTACGTAC", "ANGTACGTAC"])  # N is skipped
def test_paths_start_from_reference(inputs, caplog, reference):
    Path("reference.fasta").write_text(f">ref\n{reference}\n")
    check_paths_start_from_reference("lineagePaths.txt", "reference.fasta", [])
    assert not caplog.records


@pytest.mark.parametrize(
    "reference, root_mutations",
    [
        # The tree's root has C at 2 and G at 3; this reference has A and T there.
        ("AATTACGTAC", ["A2C", "T3G"]),
        # A root mutation at a position the paths don't reach.
        ("ACGTACGTAT", ["T10C"]),
    ],
)
def test_paths_start_from_reference_after_root_mutations(
    inputs, caplog, reference, root_mutations
):
    Path("reference.fasta").write_text(f">ref\n{reference}\n")
    check_paths_start_from_reference(
        "lineagePaths.txt", "reference.fasta", root_mutations
    )
    assert not caplog.records


def test_paths_dont_start_from_reference_after_root_mutations(inputs, caplog):
    # The root mutation starts from G at 2, and the reference has A there.
    Path("reference.fasta").write_text(">ref\nAATTACGTAC\n")
    with pytest.raises(typer.Exit):
        check_paths_start_from_reference(
            "lineagePaths.txt", "reference.fasta", ["G2C", "T3G"]
        )
    assert "at 1 positions, e.g. 2 (tree: G, reference: A)." in caplog.text


def test_paths_dont_follow_root_mutations(inputs, caplog):
    # A wrong --alignment-reference: its root mutation C2G starts from the
    # reference, but leaves G at 2, and the tree's C2A starts from C.
    with pytest.raises(typer.Exit):
        check_paths_start_from_reference("lineagePaths.txt", "reference.fasta", ["C2G"])
    assert "at 1 positions, e.g. 2 (tree: C, after C2G: G)." in caplog.text


@pytest.mark.parametrize(
    "paths, reference, message",
    [
        (PATHS, "AAGTACGTAC", "at 1 positions, e.g. 2 (tree: C, reference: A)."),
        # G2C starts from G, but C2A left A at 2.
        (
            "clade\troot_id\tfrom_tree_root\nL1\tn1\tC2A > G2C\n",
            "ACGTACGTAC",
            "at 1 positions, e.g. 2 (tree: G, after C2A: A).",
        ),
        (PATHS, "A", "at 2 positions, e.g. 2 (past the end of the reference)."),
    ],
)
def test_paths_dont_start_from_reference(inputs, caplog, paths, reference, message):
    Path("lineagePaths.txt").write_text(paths)
    Path("reference.fasta").write_text(f">ref\n{reference}\n")
    with pytest.raises(typer.Exit):
        check_paths_start_from_reference("lineagePaths.txt", "reference.fasta", [])
    assert message in caplog.text


def test_one_annotation_set(tmp_path, caplog):
    path = tmp_path / "sample_clades.tsv"
    path.write_text("sample\tannotation_1\ns1\tL1\n")
    check_one_annotation_set(str(path))
    assert not caplog.records


def test_two_annotation_sets(tmp_path, caplog):
    path = tmp_path / "sample_clades.tsv"
    path.write_text("sample\tannotation_1\tannotation_2\ns1\tL1\tX1\n")
    with pytest.raises(typer.Exit):
        check_one_annotation_set(str(path))
    assert "The tree has 2 sets of lineage annotations" in caplog.text
