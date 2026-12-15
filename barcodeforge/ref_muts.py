import logging
import re
from collections import OrderedDict

import pandas as pd
from Bio import SeqIO

log = logging.getLogger(__name__)


def _load_sample_mutations(path):
    df = pd.read_csv(path, sep="\t", names=["sample", "mutations"])
    return df


MUT_PATTERN = re.compile(r"([^:]+):([A-Za-z0-9,]+)")


def _extract_mutations(sample):
    muts_str = sample.get("mutations", "")
    if pd.isnull(muts_str) or not muts_str:
        return OrderedDict()
    # parse and build an OrderedDict in reversed order
    return OrderedDict(
        (k.strip(), v.split(",")) for k, v in reversed(MUT_PATTERN.findall(muts_str))
    )


def _reverse_mutations_to_root(muts):
    """Reverse the mutations to the root node."""
    root_muts = {}
    if not muts:
        return root_muts
    for value in muts.values():
        for i in value:
            nuc_loc = int(i[1:-1])
            # Here the tip mutations are reversed to the root node.
            # The base is the nucleotide of the tip node.
            if nuc_loc in root_muts:
                root_muts[nuc_loc]["mut"] = i[0]
            else:
                root_muts[nuc_loc] = {
                    "base": i[-1],
                    "mut": i[0],
                }
    return root_muts


def _compare_sequences(ref, root):
    """Compare the root sequence to the mutated sequence."""
    additional_muts = {}
    for i, nuc in enumerate(
        zip(
            ref.seq,
            root,
        )
    ):
        ref_nuc = nuc[0].upper()
        root_nuc = nuc[1].upper()
        # Ns, other ambiguous bases (like R) and gaps aren't mutations.
        if ref_nuc != root_nuc and ref_nuc in "ACGT" and root_nuc in "ACGT":
            additional_muts[i + 1] = {"ref": ref_nuc, "root": root_nuc}
    return additional_muts


def _sanitize_mutation_data(mutations):
    tmp_mutations = {}
    for i in mutations:
        # Note: Insertions and deletions are not included in the additional mutations list
        if "-" in mutations[i]["root"] or "-" in mutations[i]["ref"]:
            continue
        # NOTE: Reversions are not included in the additional mutations list
        if mutations[i]["ref"] == mutations[i]["root"]:
            continue
        tmp_mutations[i] = mutations[i]
    return tmp_mutations


def root_mutations(
    sample_paths_path: str, barcode_reference_path: str, alignment_reference_path: str
) -> list[str]:
    """Finds the SNPs between the barcode reference and the alignment reference, the
    sequence the tree's mutations are numbered on, such as ["T1A"] (barcode reference
    base, position, alignment reference base). Every lineage's path from the tree's
    root needs them to be a path from the barcode reference.

    If the barcode reference is a sample in `sample_paths_path` (`matUtils extract
    -S`), they come from reversing its path. Otherwise the two references are
    compared position by position. Positions where either base isn't A, C, G or T
    (indels, Ns and other ambiguous bases), and reversions, are left out. Only the
    sample paths and the two references are used, not the alignment.
    """
    sample_muts_df = _load_sample_mutations(sample_paths_path)
    ref = SeqIO.read(barcode_reference_path, "fasta")

    path = sample_muts_df.loc[sample_muts_df["sample"] == ref.id]
    if not path.empty:
        log.debug(f"Reference {ref.id} is present in sample mutations file.")
        reversed_muts = _reverse_mutations_to_root(_extract_mutations(path.iloc[0]))
        # "base" is the reference's base and "mut" the root's.
        additional_muts = {
            pos: {"ref": m["base"], "root": m["mut"]}
            for pos, m in reversed_muts.items()
        }
        log.debug(
            f"Additional mutations derived from reference {ref.id}: {additional_muts}"
        )
    else:
        aln_ref = SeqIO.read(alignment_reference_path, "fasta")
        log.info(
            f"Barcode reference {ref.id} isn't a sample in the tree, so it's compared "
            f"with {aln_ref.id}, the sequence the tree's mutations are numbered on."
        )
        additional_muts = _compare_sequences(ref, str(aln_ref.seq))

    additional_muts = _sanitize_mutation_data(additional_muts)
    mutations = [f"{m['ref']}{pos}{m['root']}" for pos, m in additional_muts.items()]
    if mutations:
        log.info(
            f"Found {len(mutations)} additional mutations to add to every lineage: "
            f"{', '.join(mutations)}"
        )
    else:
        log.info("No additional mutations found to add to lineage paths.")
    return mutations
