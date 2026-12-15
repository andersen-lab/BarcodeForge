"""Works out a tree file's format, and writes a Newick or Nexus tree as the plain
Newick that usher reads."""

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

    Members are plain strings ("newick", "nexus", "mat"), so they compare with string
    literals, and the Newick and Nexus ones can be passed straight to dendropy.
    """

    NEWICK = "newick"
    NEXUS = "nexus"
    MAT = "mat"  # an UShER mutation-annotated tree, as usher writes


EXTENSIONS = {
    ".nwk": TreeFormat.NEWICK,
    ".newick": TreeFormat.NEWICK,
    ".nexus": TreeFormat.NEXUS,
    ".pb": TreeFormat.MAT,
}


def write_newick(
    tree_path: Path | str, output_path: Path | str, tree_format: TreeFormat
) -> None:
    """Writes the tree at `tree_path` to `output_path` as Newick, with no quotes.

    `tree_format` is Newick or Nexus, as `resolve_format` gives it. Internal node
    labels are dropped; leaf labels keep their case and underscores.

    Exits if the file can't be read as a tree in that format.
    """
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


def resolve_format(tree_path: str, tree_format: str | None) -> TreeFormat:
    """The format of the tree at `tree_path`: `tree_format` (case-insensitive), or
    else from the extension (.nwk, .newick, .nexus, .pb). Exits if the tree is a
    .pb.gz, or if the extension is unknown and no format is given."""
    if tree_path.lower().endswith(".pb.gz"):
        log.error(f"'{tree_path}': .pb.gz isn't supported. Use an uncompressed .pb.")
        raise typer.Exit(1)
    if tree_format:
        resolved = TreeFormat(tree_format.lower())
    else:
        _, ext = os.path.splitext(tree_path)
        if ext.lower() not in EXTENSIONS:
            log.error(
                f"Unknown tree format for file '{tree_path}'. Extension '{ext}' is not recognized."
            )
            log.error(
                "Please specify the format using --tree-format ('newick', 'nexus' or 'mat')."
            )
            raise typer.Exit(1)
        resolved = EXTENSIONS[ext.lower()]
    log.debug(f"Resolved tree format for '{tree_path}': {resolved}")
    return resolved
