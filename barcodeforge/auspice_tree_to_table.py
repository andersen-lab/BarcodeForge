"""Source https://gist.github.com/huddlej/5d7bd023d3807c698bd18c706974f2db"""

import json
import logging
from collections.abc import Iterator
from typing import Any

import Bio.Phylo
import Bio.Phylo.BaseTree
import Bio.Phylo.Newick
import pandas as pd
import typer
from augur.utils import annotate_parents_for_tree

log = logging.getLogger(__name__)


def json_to_tree(json_dict, root=True, parent_cumulative_branch_length=None):
    """Returns a Bio.Phylo tree corresponding to the given JSON dictionary exported
    by `tree_to_json`.

    Assigns links back to parent nodes for the root of the tree.

    """
    # Check for v2 JSON which has combined metadata and tree data.
    if root and "meta" in json_dict and "tree" in json_dict:
        json_dict = json_dict["tree"]

    # Any: every key of the JSON node is copied onto the clade with setattr below,
    # so its attributes (attr, node_attrs, numdate, ...) aren't known statically.
    node: Any = Bio.Phylo.Newick.Clade()

    # v1 and v2 JSONs use different keys for strain names.
    node.name = json_dict.get("name")
    if node.name is None:  # Fallback for v1 or if "name" is not present
        node.name = json_dict.get("strain")

    # Assign all non-children attributes from the JSON node to the Clade object.
    for attr, value in json_dict.items():
        if attr != "children":
            setattr(node, attr, value)

    # Default so the child recursion can always read node.cumulative_branch_length,
    # even for a node that has children but neither 'attr' (v1) nor 'node_attrs' (v2).
    node.cumulative_branch_length = None

    # Read 'num_date' and 'div' (cumulative_branch_length) by JSON version
    # (v1 uses 'attr', v2 uses 'node_attrs').
    if hasattr(node, "attr"):  # v1 style
        node.numdate = node.attr.get("num_date")
        node.cumulative_branch_length = node.attr.get("div")
    elif hasattr(node, "node_attrs"):  # v2 style
        node.cumulative_branch_length = node.node_attrs.get("div")

    node.branch_length = 0.0
    if (
        parent_cumulative_branch_length is not None
        and node.cumulative_branch_length is not None
    ):
        node.branch_length = (
            node.cumulative_branch_length - parent_cumulative_branch_length
        )

    # Ensure branch_length is non-negative, as small floating point inaccuracies can occur.
    if node.branch_length < 0:
        node.branch_length = 0.0

    if "children" in json_dict:
        # Recursively add children to the current node.
        node.clades = [
            json_to_tree(
                child,
                root=False,
                parent_cumulative_branch_length=node.cumulative_branch_length,
            )
            for child in json_dict["children"]
        ]

    if root:
        node = annotate_parents_for_tree(node)

    return node


def process_auspice_json(
    tree_json_path: str,
    output_metadata_path: str | None,
    output_tree_path: str | None,
    include_internal_nodes: bool,
    attributes: list[str] | None,
):
    """
    Converts an Auspice JSON tree to other formats (Newick, metadata table).
    """
    # Load tree from JSON.
    try:
        with open(tree_json_path, "r", encoding="utf-8") as fh:
            tree_json_data = json.load(fh)
    except FileNotFoundError:
        log.error(f"Tree JSON file not found at '{tree_json_path}'")
        raise typer.Exit(1)
    except json.JSONDecodeError:
        log.error(f"Could not decode JSON from '{tree_json_path}'")
        raise typer.Exit(1)

    tree = json_to_tree(tree_json_data)

    # Output the tree in Newick format, if requested.
    if output_tree_path:
        try:
            Bio.Phylo.write(
                tree,
                output_tree_path,
                "newick",
            )
            log.info(f"Tree successfully written to '{output_tree_path}'")
        except Exception as e:  # noqa: BLE001 - report any write failure as a CLI error
            log.error(f"Error writing Newick tree to '{output_tree_path}': {e}")
            raise typer.Exit(1)

    if output_metadata_path:
        json_root = tree_json_data
        # v2 JSONs keep the tree under "tree", as in json_to_tree.
        if "meta" in json_root and "tree" in json_root:
            json_root = json_root["tree"]
        attributes_to_export = attributes if attributes else []

        if not attributes_to_export:  # If attributes list is empty or None, auto-detect
            attrs_set = set()
            for key in ("attr", "node_attrs", "branch_attrs"):  # v1, v2, v2
                attrs_set.update(json_root.get(key, {}).keys())

            if not attrs_set:
                log.warning(
                    "Could not auto-detect any attributes from the tree root. "
                    "The metadata output might be sparse or only contain 'name'. "
                    "Consider using --attributes to specify columns."
                )
            attributes_to_export = sorted(attrs_set)

        records = []
        for node in _nodes(json_root):
            if node.get("children") and not include_internal_nodes:
                continue
            # v1 JSONs name nodes with "strain".
            name = node.get("name")
            record = {"name": node.get("strain") if name is None else name}
            for attr_name in attributes_to_export:
                if attr_name != "name":
                    record[attr_name] = _attribute(node, attr_name)
            records.append(record)

        if records:
            df = pd.DataFrame(records)
            # "name" is always emitted first; exclude it from the attribute list so
            # `--attributes name` cannot produce two identical 'name' columns.
            final_columns = ["name"] + [
                attr
                for attr in attributes_to_export
                if attr in df.columns and attr != "name"
            ]
            # Add any other columns that might have been added but were not in attributes_to_export.
            for col in df.columns:
                if col not in final_columns:
                    final_columns.append(col)
            df = df[final_columns]
        else:
            df = pd.DataFrame(columns=["name"] + attributes_to_export)

        try:
            df.to_csv(
                output_metadata_path,
                sep="\t",
                header=True,
                index=False,
            )
            log.info(f"Metadata successfully written to '{output_metadata_path}'")
        except Exception as e:  # noqa: BLE001 - report any write failure as a CLI error
            log.error(f"Error writing metadata to '{output_metadata_path}': {e}")
            raise typer.Exit(1)

    if not output_tree_path and not output_metadata_path:
        # This case should be handled by the CLI command to require at least one output.
        # However, a warning here is fine if called directly.
        log.warning(
            "No output requested. Use --output-tree-path and/or --output-metadata-path."
        )


def _nodes(node: dict) -> Iterator[dict]:
    """A JSON tree node and all of its descendants, parents first."""
    yield node
    for child in node.get("children", []):
        yield from _nodes(child)


def _attribute(node: dict, name: str) -> Any:
    """The value of attribute `name` on a JSON tree node, or None.

    Looks in node_attrs and branch_attrs (v2), then attr (v1), then the node itself.
    Unwraps {"value": ...} and joins lists with ";".
    """
    places = [node.get(key, {}) for key in ("node_attrs", "branch_attrs", "attr")]
    places.append({k: v for k, v in node.items() if k != "children"})
    value = next((attrs[name] for attrs in places if name in attrs), None)
    if isinstance(value, dict) and "value" in value:
        value = value["value"]
    if isinstance(value, list):
        value = ";".join(map(str, value))
    return value
