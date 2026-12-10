import pytest
import typer

from barcodeforge.format_tree import _remove_quotes_from_file, convert_nexus_to_newick

NEXUS = """#NEXUS
BEGIN TAXA;
    DIMENSIONS NTAX=3;
    TAXLABELS A B C;
END;
BEGIN TREES;
    TRANSLATE
        1 A,
        2 B,
        3 C;
    TREE tree1 = (1,(2,3));
END;
"""
NEWICK = "(A:0.1,(B:0.2,C:0.3):0.4);"


@pytest.mark.parametrize(
    "content, input_format, expected",
    [(NEXUS, "nexus", "(A,(B,C));\n"), (NEWICK, "newick", NEWICK + "\n")],
)
@pytest.mark.parametrize("reformat_tree", [False, True])
def test_convert_nexus_to_newick(
    tmp_path, content, input_format, expected, reformat_tree
):
    tree = tmp_path / "in.tree"
    tree.write_text(content)
    out = tmp_path / "out.nwk"
    convert_nexus_to_newick(
        tree, out, input_format=input_format, reformat_tree=reformat_tree
    )
    assert out.read_text() == expected


def test_input_file_not_found(tmp_path):
    with pytest.raises(FileNotFoundError):
        convert_nexus_to_newick(tmp_path / "missing.nexus", tmp_path / "out.nwk")


@pytest.mark.parametrize(
    ("content", "read_as"),
    [
        ("((A:0.1,B:0.2):0.3,C:0.4);", "nexus"),  # a Newick tree read as Nexus
        ("#NEXUS\nBEGIN TREES;\n  TREE t1 = ((A,B),C);\nEND;\n", "newick"),
        ("", "nexus"),  # empty file: dendropy raises AttributeError
        ("", "newick"),
        # Nexus with no TREES block: dendropy raises ValueError
        (
            "#NEXUS\nBEGIN TAXA;\n  DIMENSIONS NTAX=2;\n  TAXLABELS A B;\nEND;\n",
            "nexus",
        ),
    ],
)
def test_wrong_input_format_aborts_with_message(tmp_path, content, read_as, caplog):
    # Used to end in a dendropy traceback.
    tree_file = tmp_path / "tree.txt"
    tree_file.write_text(content)
    with pytest.raises(typer.Exit):
        convert_nexus_to_newick(tree_file, tmp_path / "out.nwk", input_format=read_as)
    assert f"as a {read_as} tree" in caplog.text


@pytest.mark.parametrize(
    "content, expected",
    [
        ("A'B\"C'D\"E", "ABCDE"),
        ("\"'ABC'\"", "ABC"),
        ("\"''\"'", ""),
        ("ABC", "ABC"),
        ("", ""),
    ],
)
def test_remove_quotes_from_file(tmp_path, content, expected):
    path = tmp_path / "tree.nwk"
    path.write_text(content)
    _remove_quotes_from_file(path)
    assert path.read_text() == expected
