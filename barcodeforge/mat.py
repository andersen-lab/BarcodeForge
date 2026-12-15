"""Checks for an UShER mutation-annotated tree (MAT) given to `barcode`.

A MAT goes straight to matUtils, without an alignment or usher. Without --lineages,
it uses its own lineage names, so the tree must have only one set of them.
"""

import logging

import typer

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
