"""Builds a barcode from the lineage paths that `matUtils extract -C` writes."""

# This script is a modified version of the https://github.com/andersen-lab/Freyja/blob/main/freyja/convert_paths2barcodes.py

import logging
import re
from collections.abc import Sequence

import pandas as pd
import typer

log = logging.getLogger(__name__)


def read_lineage_paths(lineage_paths_path: str) -> pd.DataFrame:
    """Reads a `matUtils extract -C` lineage paths file as strings, so lineages
    named "NA" or "1" keep their names. Exits if it has no lineages."""
    try:
        paths = pd.read_csv(
            lineage_paths_path, sep="\t", dtype=str, keep_default_na=False
        )
    except pd.errors.EmptyDataError:  # a zero-byte file
        paths = pd.DataFrame()
    if paths.empty:
        log.error(
            "matUtils found no lineages on the tree. Check that the sample names in "
            "--lineages are in the tree, or, for a mutation-annotated tree without "
            "--lineages, that it has lineage annotations."
        )
        raise typer.Exit(1)
    return paths


def _parse_tree_paths(df: pd.DataFrame) -> pd.DataFrame:
    """
    Parses lineage paths from a DataFrame and extracts clade information.
    This function processes a DataFrame containing lineage paths, extracting clade names
    and their corresponding mutations from the 'from_tree_root' column. It creates a new DataFrame
    with clade names as the index and a list of mutations for each clade.
    Args:
        df (pd.DataFrame): DataFrame containing lineage paths with columns 'clade' and 'from_tree_root'.
    Returns:
        pd.DataFrame: A DataFrame with clade names as the index and a list of mutations for each clade.
    """
    df = df.set_index("clade")
    df = df[~df.index.duplicated(keep="last")]
    df["from_tree_root"] = df["from_tree_root"].apply(
        lambda x: x.replace(" ", "").strip(">").split(">")
    )
    return df


def _convert_to_barcodes(df: pd.DataFrame) -> pd.DataFrame:
    """
    Converts lineage paths DataFrame to barcodes DataFrame.
    This function takes a DataFrame with lineage paths and converts it into a
    barcodes DataFrame, where each column represents a mutation and each row
    represents a clade. The mutations are encoded as binary values, indicating
    whether a mutation is present in a clade or not. The function also handles
    the separation of combined mutations and checks for reversion pairs.
    Args:
        df (pd.DataFrame): DataFrame containing lineage paths with columns 'clade' and 'from_tree_root'.
    Returns:
        pd.DataFrame: A DataFrame where each column represents a mutation and each row represents a clade.
                      The values are binary, indicating the presence of mutations.
    """
    # builds simple barcodes, not accounting for reversions
    df_barcodes = pd.DataFrame()
    for clade in df.index:
        # sparse,binary encoding
        cladeSeries = pd.Series(
            {
                c: df.loc[clade, "from_tree_root"].count(c)
                for c in df.loc[clade, "from_tree_root"]
            },
            name=clade,
        )
        df_barcodes = pd.concat((df_barcodes, cladeSeries), axis=1)

    df_barcodes = df_barcodes.T
    df_barcodes = df_barcodes.fillna(0)
    temp = pd.DataFrame()
    dropList = []
    for c in df_barcodes.columns:
        # if column includes multiple mutations,
        # split into separate columns and concatenates
        if "," in c:
            for mt in c.split(","):
                if mt not in temp.columns:
                    temp = pd.concat((temp, df_barcodes[c].rename(mt)), axis=1)
                else:
                    # to handle multiple different groups with mut
                    temp[mt] += df_barcodes[c]
            dropList.append(c)
    df_barcodes = df_barcodes.drop(columns=dropList)
    df_barcodes = pd.concat((df_barcodes, temp), axis=1)
    df_barcodes = df_barcodes.T.groupby(level=0).sum().T

    # drop columns with empty strings
    # Warning: this is a hack to deal with empty strings in the O/P from matUtils extract.
    if "" in df_barcodes.columns:
        df_barcodes = df_barcodes.drop(columns="")
    return df_barcodes


def _reversion_checking(df_barcodes: pd.DataFrame) -> pd.DataFrame:
    """
    Check for reversion pairs in the barcodes DataFrame.
    This function identifies pairs of mutations that are reversions of each other
    and adjusts the counts accordingly.
    Args:
        df_barcodes (pd.DataFrame): DataFrame containing barcodes with mutations as columns.
    Returns:
        pd.DataFrame: The DataFrame with reversion pairs adjusted.
    """
    flipPairs = [
        (d, d[-1] + d[1 : len(d) - 1] + d[0])
        for d in df_barcodes.columns
        if (d[-1] + d[1 : len(d) - 1] + d[0]) in df_barcodes.columns
    ]
    flipPairs = [list(fp) for fp in list(set(flipPairs))]
    # subtract lower of two pair counts to get the lineage defining mutations
    for fp in flipPairs:
        df_barcodes[fp] = df_barcodes[fp].subtract(df_barcodes[fp].min(axis=1), axis=0)
    # drop all unused mutations (i.e. paired mutations with reversions)
    df_barcodes = df_barcodes.drop(
        columns=df_barcodes.columns[df_barcodes.sum(axis=0) == 0]
    )
    return df_barcodes


def _check_allele_consistency(df_barcodes: pd.DataFrame):
    """
    Extract columns and ensure for every position ([1:-1]) there is only 1 reference allele ([0]).
    Additionally check if any lineage has multiple alternative alleles at the same position.
    """
    positions = df_barcodes.columns.str[1:-1]
    refs = df_barcodes.columns.str[0]

    # Check for multiple reference alleles at the same position
    ref_series = pd.Series(refs.values, index=positions)
    bad_pos = ref_series.groupby(level=0).nunique()
    bad_pos = bad_pos[bad_pos > 1]
    if not bad_pos.empty:
        pos = bad_pos.index[0]
        conflicting = ref_series[pos].unique()
        log.error(
            f"Position {pos} has multiple reference alleles: {', '.join(repr(a) for a in conflicting)}"
        )
        raise typer.Exit(1)

    # Convert to presence/absence before summing per position per lineage,
    # so only distinct alleles are counted (not raw mutation counts).
    presence = (df_barcodes > 0).astype(int)
    pos_sums = presence.T.groupby(positions.values).sum().T
    invalid_mask = pos_sums > 1
    if invalid_mask.any(axis=None):
        offending_pos = invalid_mask.columns[invalid_mask.any(axis=0)][0]
        lineages = pos_sums.index[invalid_mask[offending_pos]].tolist()
        log.error(
            f"Position {offending_pos} has multiple alternative alleles in lineages: {lineages}"
        )
        raise typer.Exit(1)


def _identify_chains(df_barcodes: pd.DataFrame) -> list:
    """
    Identify sequential mutations in the barcodes DataFrame.
    This function looks for mutations that can be sequentially combined
    based on the last character of the mutation strings.
    Args:
        df_barcodes (pd.DataFrame): DataFrame containing barcodes with mutations as columns.
    Returns:
        list: A list of lists, where each inner list contains three elements:
              [original mutation, next mutation, combined mutation].
    """

    sites = [d[0 : len(d) - 1] for d in df_barcodes.columns]
    flip_sites = [d[-1] + d[1 : len(d) - 1] for d in df_barcodes.columns]
    # for each mutation, find possible sequential mutations
    seq_muts = [
        [d, df_barcodes.columns[j], d[0 : len(d) - 1] + df_barcodes.columns[j][-1]]
        for i, d in enumerate(df_barcodes.columns)
        for j in range(len(sites))
        if (
            (flip_sites[i] == sites[j])
            and (d[-1] + d[1 : len(d) - 1] + d[0]) != df_barcodes.columns[j]
        )
    ]

    # confirm that mutation sequence is actually observed
    seq_muts = [
        sm
        for sm in seq_muts
        if df_barcodes[(df_barcodes[sm[0]] > 0) & (df_barcodes[sm[1]] > 0)].shape[0] > 0
    ]

    mut_sites = [_position(sm[2]) for sm in seq_muts]
    # return only one mutation per site for each iteration
    seq_muts = [
        seq_muts[i] for i, ms in enumerate(mut_sites) if ms not in mut_sites[:i]
    ]
    return seq_muts


def _check_mutation_chain(df_barcodes: pd.DataFrame) -> pd.DataFrame:
    # case when (non-reversion) mutation happens in site with existing mutation
    seq_muts = _identify_chains(df_barcodes)
    while len(seq_muts) > 0:
        # combine mutations string into single mutation
        for i, sm in enumerate(seq_muts):
            lin_seq = df_barcodes[(df_barcodes[sm[0]] > 0) & (df_barcodes[sm[1]] > 0)]
            if sm[2] not in df_barcodes.columns:
                # combination leads to new mutation
                newCol = pd.Series(
                    [(1 if dfi in lin_seq.index else 0) for dfi in df_barcodes.index],
                    name=sm[2],
                    index=df_barcodes.index,
                )
                df_barcodes = pd.concat([df_barcodes, newCol], axis=1)
            else:
                # combining leads to already existing mutation
                # just add in that mutation
                df_barcodes.loc[lin_seq.index, sm[2]] += 1
            # remove constituent mutations
            df_barcodes.loc[lin_seq.index, sm[0:2]] -= 1
        # drop all unused mutations
        df_barcodes = df_barcodes.drop(
            columns=df_barcodes.columns[df_barcodes.sum(axis=0) == 0]
        )
        # in case mutation path leads to a return to the reference.
        df_barcodes = _reversion_checking(df_barcodes)
        seq_muts = _identify_chains(df_barcodes)
    _check_allele_consistency(df_barcodes)
    # The barcode should be a binary sparse matrix
    assert df_barcodes.isin([0, 1]).all(axis=None), "Barcode matrix should be binary"
    return df_barcodes


def build_barcode(
    lineage_paths_path: str, extra_mutations: Sequence[str] = (), prefix: str = ""
) -> pd.DataFrame:
    """Builds the barcode from a `matUtils extract -C` lineage paths file, with
    `extra_mutations` (such as ["T1A"]) added to every lineage's path.

    Returns one row per lineage and one column per mutation, sorted by position. A
    value is 1 if the lineage has the mutation, else 0. Rows are named
    `{prefix}-{lineage}` (just `{lineage}` with no prefix) with `_` replaced by `-`;
    a lineage named "unclassified" is dropped.

    Exits if the file has no lineages, if a position has two reference alleles, or
    if a lineage has two alternative alleles at one position.
    """
    log.debug(f"Reading lineage paths from: {lineage_paths_path}")
    df = _parse_tree_paths(read_lineage_paths(lineage_paths_path))
    if extra_mutations:
        # The reference-to-root mutations happen before the tree's own, so they go
        # first. (The barcode would be the same anywhere: it counts mutations.)
        group = ",".join(extra_mutations)
        df["from_tree_root"] = df["from_tree_root"].apply(lambda path: [group] + path)
    df_barcodes = _convert_to_barcodes(df)
    if prefix:
        df_barcodes.index = [prefix + "-" + str(i) for i in df_barcodes.index]
    df_barcodes = _reversion_checking(df_barcodes)
    df_barcodes = _check_mutation_chain(df_barcodes)
    df_barcodes.index = [i.replace("_", "-") for i in df_barcodes.index]
    df_barcodes = df_barcodes.reindex(
        sorted(df_barcodes.columns, key=_position), axis=1
    )
    if "unclassified" in df_barcodes.index:
        df_barcodes = df_barcodes.drop(index="unclassified")
    return df_barcodes


def _position(mutation: str) -> int:
    """The position in a mutation such as "A123T"."""
    match = re.search(r"\d+", mutation)
    if match is None:
        raise ValueError(
            f"Cannot extract a numeric position from mutation '{mutation}'"
        )
    return int(match.group())
