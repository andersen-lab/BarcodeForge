"""Checks for an UShER mutation-annotated tree (MAT) given to `barcode`.

A MAT goes straight to matUtils, without an alignment or usher, so two things the
Newick route gets from building the tree itself are checked here: the tree has one
set of lineage names, and its mutations start from the barcode reference.
"""

import logging
import re

import typer
from Bio import SeqIO

from .generate_barcodes import read_lineage_paths

log = logging.getLogger(__name__)


def check_one_annotation_set(sample_clades_path: str) -> None:
    """Exits if `matUtils summary -C`'s output shows more than one set of lineage
    annotations on the tree."""
    # A tree can carry several sets of lineage names (the public SARS-CoV-2 tree has
    # Nextstrain clades and Pango lineages). matUtils extract -C writes the paths of
    # every set together, which would mix the naming schemes in one barcode.
    # The header is "sample" followed by one column per set.
    with open(sample_clades_path) as f:
        sets = len(f.readline().rstrip("\n").split("\t")) - 1
    if sets > 1:
        log.error(
            f"The tree has {sets} sets of lineage annotations, and a barcode needs "
            "one. Pass the lineages to use with --lineages; "
            f"{sample_clades_path} lists each sample's lineage in every set."
        )
        raise typer.Exit(1)


def check_paths_start_from_reference(
    lineage_paths_path: str,
    barcode_reference_path: str,
    root_mutations: list[str],
) -> None:
    """Exits if `matUtils extract -C`'s output has no lineages, or if the tree's
    mutations, with `root_mutations` put first in every path, don't start from the
    barcode reference's bases (the tree was built on another reference than
    --alignment-reference, or the default, the barcode reference)."""
    paths = read_lineage_paths(lineage_paths_path)
    reference = str(SeqIO.read(barcode_reference_path, "fasta").seq).upper()

    # matUtils numbers the mutations on the tree's reference, so the first mutation
    # at a position in a path starts from that reference's base, and each later one
    # from the base the one before it left. The root mutations go first, as in the
    # barcode, to turn them into paths from the barcode reference.
    root = " ".join(root_mutations)
    mismatches = {}
    for path in paths["from_tree_root"]:
        last = {}  # position: the last mutation there, such as "C2A"
        for mutation in re.finditer(r"([A-Z])(\d+)([A-Z])", f"{root} {path}"):
            parent, position = mutation[1], int(mutation[2])
            if position in last:
                if parent != (base := last[position][-1]):
                    mismatches[position] = (
                        f"{position} (tree: {parent}, after {last[position]}: {base})"
                    )
            elif position > len(reference):
                mismatches[position] = f"{position} (past the end of the reference)"
            elif (base := reference[position - 1]) in "ACGT" and base != parent:
                mismatches[position] = f"{position} (tree: {parent}, reference: {base})"
            last[position] = mutation[0]
    if mismatches:
        log.error(
            "The tree's mutations don't start from the barcode reference's bases at "
            f"{len(mismatches)} positions, e.g. {mismatches[min(mismatches)]}. "
            "Check that --alignment-reference is the sequence the tree was built on."
        )
        raise typer.Exit(1)
