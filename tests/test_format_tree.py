import pytest
import typer

from barcodeforge.format_tree import write_newick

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
    "name, content, tree_format, expected",
    [
        ("in.tree", NEXUS, "nexus", "(A,(B,C));\n"),
        ("in.tree", NEXUS, "Nexus", "(A,(B,C));\n"),  # case-insensitive
        ("in.tree", NEWICK, "newick", NEWICK + "\n"),
        # No format given: it comes from the extension.
        ("in.nexus", NEXUS, None, "(A,(B,C));\n"),
        ("in.nwk", NEWICK, None, NEWICK + "\n"),
        ("in.NEWICK", NEWICK, None, NEWICK + "\n"),
        # dendropy quotes labels with underscores; the output has no quotes.
        ("in.nwk", "(seq_1,'seq 2');", None, "(seq_1,seq_2);\n"),
        # A rooted tree: no "[&R]", which usher would read as part of A's name.
        ("in.nexus", NEXUS.replace("tree1 =", "tree1 = [&R]"), None, "(A,(B,C));\n"),
        ("in.nwk", "[&R] " + NEWICK, None, NEWICK + "\n"),
    ],
)
def test_write_newick(tmp_path, name, content, tree_format, expected):
    tree = tmp_path / name
    tree.write_text(content)
    out = tmp_path / "out.nwk"
    write_newick(tree, out, tree_format)
    assert out.read_text() == expected


def test_unknown_extension_exits(tmp_path, caplog):
    tree = tmp_path / "tree.txt"
    tree.write_text(NEWICK)
    with pytest.raises(typer.Exit):
        write_newick(tree, tmp_path / "out.nwk")
    assert "Extension '.txt' is not recognized" in caplog.text
    assert not (tmp_path / "out.nwk").exists()


def test_input_file_not_found(tmp_path):
    with pytest.raises(FileNotFoundError):
        write_newick(tmp_path / "missing.nexus", tmp_path / "out.nwk")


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
        write_newick(tree_file, tmp_path / "out.nwk", read_as)
    assert f"as a {read_as} tree" in caplog.text
