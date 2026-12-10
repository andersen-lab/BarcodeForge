from contextlib import nullcontext

import pandas as pd
import pytest
import typer

from barcodeforge.generate_barcodes import (
    check_allele_consistency,
    check_mutation_chain,
    check_no_flip_pairs,
    convert_to_barcodes,
    create_barcodes_from_lineage_paths,
    parse_tree_paths,
    replace_underscore_with_dash,
    reversion_checking,
)


def test_parse_tree_paths_and_convert_to_barcodes():
    df = pd.DataFrame(
        {"clade": ["A", "B"], "from_tree_root": [">T123C>G456A", ">C789T"]}
    )
    parsed = parse_tree_paths(df)
    assert parsed.loc["A", "from_tree_root"] == ["T123C", "G456A"]
    barcodes = convert_to_barcodes(parsed)
    assert barcodes.loc["A", "T123C"] == 1
    assert barcodes.loc["B", "C789T"] == 1


def test_reversion_checking():
    # C123T reverses T123C in lineage C, so both drop out there.
    df = pd.DataFrame(
        {"T123C": [1, 0, 1], "C123T": [0, 0, 1], "G456A": [1, 1, 0]},
        index=["A", "B", "C"],
    )
    assert reversion_checking(df).to_dict() == {
        "T123C": {"A": 1, "B": 0, "C": 0},
        "G456A": {"A": 1, "B": 1, "C": 0},
    }


def test_check_mutation_chain_combines_mutations_at_one_site():
    df = pd.DataFrame(
        {"A225G": [1], "A225T": [1], "C225A": [1], "G225T": [1], "T225C": [2]},
        index=["lineage"],
    )
    pd.testing.assert_frame_equal(
        check_mutation_chain(df), pd.DataFrame({"A225C": [1]}, index=["lineage"])
    )


def test_check_mutation_chain_non_binary_values():
    df = pd.DataFrame(
        {
            "A225G": [1],
            "A225T": [1],
            "C225A": [1],
            "G225T": [1],
            "T225C": [2],
            "C123A": [-1],
        },
        index=["lineage"],
    )
    with pytest.raises(AssertionError, match="Barcode matrix should be binary"):
        check_mutation_chain(df)


def test_replace_underscore_with_dash():
    df = pd.DataFrame({"value": [1, 2]}, index=["lineage_A", "lineage_B"])
    assert list(replace_underscore_with_dash(df).index) == ["lineage-A", "lineage-B"]


@pytest.mark.parametrize(
    "columns, index, expectation",
    [
        ({"A123T": [1, 0], "A123C": [0, 1]}, ["L1", "L2"], nullcontext()),
        # Two reference alleles at 123.
        ({"A123T": [1, 0], "C123G": [0, 1]}, ["L1", "L2"], pytest.raises(typer.Exit)),
        # One lineage with two alleles at 123.
        ({"A123T": [1], "A123C": [1]}, ["L1"], pytest.raises(typer.Exit)),
    ],
)
def test_check_allele_consistency(columns, index, expectation):
    with expectation:
        check_allele_consistency(pd.DataFrame(columns, index=index))


@pytest.mark.parametrize(
    "columns, expectation",
    [
        (["mut1", "mut2"], nullcontext()),
        (["A123T", "T123A"], pytest.raises(typer.Exit)),
    ],
)
def test_check_no_flip_pairs(tmp_path, columns, expectation):
    path = tmp_path / "barcodes.feather"
    barcodes = pd.DataFrame([[1, 0], [0, 1]], index=["L1", "L2"], columns=columns)
    barcodes.reset_index(names="index").to_feather(path)
    with expectation:
        check_no_flip_pairs(str(path))


def test_create_barcodes_from_lineage_paths(tmp_path):
    paths = tmp_path / "lineage_paths.tsv"
    paths.write_text("clade\tfrom_tree_root\nLineageA\t>A123T>T456C\nLineageB\t>G789A")
    out = tmp_path / "barcodes.feather"
    create_barcodes_from_lineage_paths(str(paths), str(out))
    # Read the way Freyja reads it.
    barcodes = pd.read_feather(out).set_index("index").rename_axis(None)
    assert barcodes.to_csv() == (
        ",A123T,T456C,G789A\nLineageA,1.0,1.0,0.0\nLineageB,0.0,0.0,1.0\n"
    )
