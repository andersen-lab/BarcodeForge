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
