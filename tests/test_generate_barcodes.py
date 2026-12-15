import pandas as pd
import pytest
import typer

from barcodeforge.generate_barcodes import build_barcode

# The header `matUtils extract -C` writes.
HEADER = "clade\troot_id\tfrom_tree_root\n"


def _build(tmp_path, paths, prefix=""):
    """build_barcode's result as CSV, after a Feather round trip like the CLI's."""
    lineage_paths = tmp_path / "lineagePaths.txt"
    lineage_paths.write_text(HEADER + paths)
    feather = tmp_path / "barcode.feather"
    build_barcode(str(lineage_paths), prefix=prefix).reset_index(
        names="index"
    ).to_feather(feather)
    return pd.read_feather(feather).set_index("index").rename_axis(None).to_csv()


@pytest.mark.parametrize(
    "paths, prefix, expected",
    [
        # Mutations in one group get a column each.
        (
            "L1\tnode_1\tA123T > T456C,G789A\nL2\tnode_2\tA123T\n",
            "",
            ",A123T,T456C,G789A\nL1,1.0,1.0,1.0\nL2,1.0,0.0,0.0\n",
        ),
        # A reversion cancels the mutation.
        (
            "L1\tnode_1\tA123T > T123A,G789A\nL2\tnode_2\tA123T\n",
            "",
            ",A123T,G789A\nL1,0.0,1.0\nL2,1.0,0.0\n",
        ),
        # A225G then G225T is A225T.
        (
            "L1\tnode_1\tA225G > G225T\nL2\tnode_2\tA225G\n",
            "",
            ",A225G,A225T\nL1,0.0,1\nL2,1.0,0\n",
        ),
        (
            "lin_A\tnode_1\tA1T\nlin_B\tnode_2\tC3G\n",
            "RSVa",
            ",A1T,C3G\nRSVa-lin-A,1.0,0.0\nRSVa-lin-B,0.0,1.0\n",
        ),
        (
            "L1\tnode_1\tA1T\nunclassified\tnode_2\tC3G\n",
            "",
            ",A1T,C3G\nL1,1.0,0.0\n",
        ),
        # A lineage listed twice keeps its last path.
        (
            "L1\tnode_1\tA1T\nL1\tnode_2\tC3G\nL2\tnode_3\tG6A\n",
            "",
            ",C3G,G6A\nL1,1.0,0.0\nL2,0.0,1.0\n",
        ),
        ("L1\tnode_1\tG100A,A9T,C20G\n", "", ",A9T,C20G,G100A\nL1,1,1,1\n"),
        # A lineage at the root, with no mutations, is kept.
        ("L1\tnode_1\t\nL2\tnode_2\tA1T\n", "", ",A1T\nL1,0.0\nL2,1.0\n"),
        # Names are read as text: "NA" isn't missing, and "1" isn't a number.
        (
            "NA\tnode_1\tA1T\n1\tnode_2\tC3G\n",
            "",
            ",A1T,C3G\nNA,1.0,0.0\n1,0.0,1.0\n",
        ),
    ],
)
def test_build_barcode(tmp_path, paths, prefix, expected):
    assert _build(tmp_path, paths, prefix) == expected


@pytest.mark.parametrize(
    "paths, message",
    [
        (
            "L1\tnode_1\tA123T\nL2\tnode_2\tC123G\n",
            "Position 123 has multiple reference alleles: 'A', 'C'",
        ),
        (
            "L1\tnode_1\tA123T,A123C\n",
            "Position 123 has multiple alternative alleles in lineages: ['L1']",
        ),
    ],
)
def test_build_barcode_exits_on_conflicting_alleles(tmp_path, caplog, paths, message):
    with pytest.raises(typer.Exit):
        _build(tmp_path, paths)
    assert message in caplog.text


@pytest.mark.parametrize("text", ["", HEADER])  # a zero-byte file, or just the header
def test_build_barcode_exits_without_lineages(tmp_path, caplog, text):
    lineage_paths = tmp_path / "lineagePaths.txt"
    lineage_paths.write_text(text)
    with pytest.raises(typer.Exit):
        build_barcode(str(lineage_paths))
    assert "matUtils found no lineages on the tree." in caplog.text
