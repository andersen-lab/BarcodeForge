"""Writes a Newick or Nexus tree file as the plain Newick that usher reads."""

import logging
import os
import re
from enum import StrEnum
from pathlib import Path

import dendropy
import typer
from dendropy.utility.error import DataParseError

log = logging.getLogger(__name__)


class TreeFormat(StrEnum):
    """Tree file formats accepted by `--tree-format`.

    Members are plain strings ("newick", "nexus"), so they can be passed straight to
    dendropy and compared with string literals.
    """

    NEWICK = "newick"
    NEXUS = "nexus"


EXTENSIONS = {
    ".nwk": TreeFormat.NEWICK,
    ".newick": TreeFormat.NEWICK,
    ".nexus": TreeFormat.NEXUS,
}


def write_newick(
    tree_path: Path | str, output_path: Path | str, tree_format: str | None = None
) -> None:
    """Writes the tree at `tree_path` to `output_path` as Newick, with no quotes.

    The format is `tree_format` (case-insensitive), or else comes from the extension:
    .nwk and .newick are Newick, .nexus is Nexus. Internal node labels are dropped;
    leaf labels keep their case and underscores.

    Exits if the extension is unknown and no format is given, or if the file can't
    be read as a tree in that format.
    """
    tree_format = _resolve_format(str(tree_path), tree_format)
    try:
        tree = dendropy.Tree.get_from_path(
            str(tree_path),
            tree_format,
            suppress_leaf_node_taxa=False,
            suppress_internal_node_taxa=True,
            case_sensitive_taxon_labels=True,
            preserve_underscores=True,
        )
    # dendropy reports some bad files without a DataParseError: a Nexus file with no
    # trees raises ValueError ("No trees in data source"), and an empty Nexus file
    # raises AttributeError.
    except (DataParseError, ValueError, AttributeError) as e:
        log.error(
            f"Could not read '{tree_path}' as a {tree_format} tree. "
            f"Check the file or --tree-format. Details: {e}"
        )
        raise typer.Exit(1) from e
    # dendropy quotes labels that contain underscores; usher wants them bare. Without
    # suppress_rooting, a rooted tree starts with "[&R] ", which usher reads as part
    # of the first tip's name.
    newick = tree.as_string(schema="newick", suppress_rooting=True)
    newick = re.sub(r"['\"]", "", newick)
    Path(output_path).write_text(newick)


def _resolve_format(tree_path: str, tree_format: str | None) -> TreeFormat:
    if tree_format:
        resolved = TreeFormat(tree_format.lower())
    else:
        _, ext = os.path.splitext(tree_path)
        if ext.lower() not in EXTENSIONS:
            log.error(
                f"Unknown tree format for file '{tree_path}'. Extension '{ext}' is not recognized."
            )
            log.error(
                "Please specify the format using --tree-format ('newick' or 'nexus')."
            )
            raise typer.Exit(1)
        resolved = EXTENSIONS[ext.lower()]
    log.debug(f"Resolved tree format for '{tree_path}': {resolved}")
    return resolved
