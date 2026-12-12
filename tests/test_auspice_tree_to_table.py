import json

import pytest
import typer

from barcodeforge.auspice_tree_to_table import json_to_tree, process_auspice_json

AUSPICE = {
    "meta": {},
    "tree": {
        "name": "root",
        "node_attrs": {"div": 0.0, "country": {"value": "USA"}},
        "children": [
            {"name": "A", "node_attrs": {"div": 0.1, "country": {"value": "USA"}}},
            {"name": "B", "node_attrs": {"div": 0.2, "country": {"value": "CAN"}}},
        ],
    },
}


def test_json_to_tree():
    tree = json_to_tree(AUSPICE)
    assert tree.name == "root"
    assert [c.name for c in tree.clades] == ["A", "B"]
    assert tree.clades[0].branch_length == pytest.approx(0.1)
    assert tree.clades[0].parent is tree


def test_process_auspice_json(tmp_path):
    json_path = tmp_path / "tree.json"
    json_path.write_text(json.dumps(AUSPICE))
    meta_out = tmp_path / "meta.tsv"
    tree_out = tmp_path / "tree.nwk"
    process_auspice_json(
        tree_json_path=str(json_path),
        output_metadata_path=str(meta_out),
        output_tree_path=str(tree_out),
        include_internal_nodes=False,
        attributes=None,  # taken from the root: country, div
    )
    assert meta_out.read_text() == "name\tcountry\tdiv\nA\tUSA\t0.1\nB\tCAN\t0.2\n"
    assert tree_out.read_text() == "(A:0.1,B:0.2)root:0;\n"


@pytest.mark.parametrize(
    "content, message",
    [(None, "Tree JSON file not found"), ("not valid", "Could not decode JSON")],
)
def test_process_auspice_json_bad_input(tmp_path, caplog, content, message):
    json_path = tmp_path / "tree.json"
    if content is not None:
        json_path.write_text(content)
    with pytest.raises(typer.Exit):
        process_auspice_json(
            tree_json_path=str(json_path),
            output_metadata_path=str(tmp_path / "meta.tsv"),
            output_tree_path=None,
            include_internal_nodes=False,
            attributes=None,
        )
    assert message in caplog.text


V1 = {
    "strain": "root",
    "attr": {"div": 0.0, "country": "USA"},
    "children": [
        {"strain": "A", "attr": {"div": 0.1, "country": "USA", "hosts": ["a", "b"]}},
        {"strain": "B", "attr": {"div": 0.2}, "branch_attrs": {"labels": "x"}},
    ],
}


@pytest.mark.parametrize(
    "tree, attributes, include_internal_nodes, expected",
    [
        # v1: names from "strain", attributes from "attr"; lists are joined.
        (
            V1,
            ["country", "hosts", "name"],
            False,
            "name\tcountry\thosts\nA\tUSA\ta;b\nB\t\t\n",
        ),
        # branch_attrs, and keys on the node itself.
        (
            V1,
            ["labels", "strain"],
            True,
            "name\tlabels\tstrain\nroot\t\troot\nA\t\tA\nB\tx\tB\n",
        ),
        # Only what the JSON holds: branch lengths computed from div aren't found.
        (
            AUSPICE,
            ["div", "branch_length"],
            False,
            "name\tdiv\tbranch_length\nA\t0.1\t\nB\t0.2\t\n",
        ),
    ],
)
def test_process_auspice_json_attributes(
    tmp_path, tree, attributes, include_internal_nodes, expected
):
    json_path = tmp_path / "tree.json"
    json_path.write_text(json.dumps(tree))
    meta_out = tmp_path / "meta.tsv"
    process_auspice_json(
        tree_json_path=str(json_path),
        output_metadata_path=str(meta_out),
        output_tree_path=None,
        include_internal_nodes=include_internal_nodes,
        attributes=attributes,
    )
    assert meta_out.read_text() == expected
