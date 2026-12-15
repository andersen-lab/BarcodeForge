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
    """{position: (tip base, root base)} for each position the path changes."""
    bases = {}
    for value in muts.values():
        for i in value:
            nuc_loc = int(i[1:-1])
            # The path is reversed, so the first mutation seen at a position leaves
            # the tip's base, and the last one starts from the root's.
            tip_base = bases[nuc_loc][0] if nuc_loc in bases else i[-1]
            bases[nuc_loc] = (tip_base, i[0])
    return bases


def _snps(bases) -> list[str]:
    """Mutations such as "T1A" from {position: (reference base, root base)}, where
    both bases are A, C, G or T (case aside) and differ: gaps, Ns, other ambiguous
    bases and reversions are left out."""
    snps = []
    for position, (ref_base, root_base) in bases.items():
        ref_base, root_base = ref_base.upper(), root_base.upper()
        if ref_base != root_base and ref_base in "ACGT" and root_base in "ACGT":
            snps.append(f"{ref_base}{position}{root_base}")
    return snps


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
        bases = _reverse_mutations_to_root(_extract_mutations(path.iloc[0]))
    else:
        aln_ref = SeqIO.read(alignment_reference_path, "fasta")
        log.info(
            f"Barcode reference {ref.id} isn't a sample in the tree, so it's compared "
            f"with {aln_ref.id}, the sequence the tree's mutations are numbered on."
        )
        bases = dict(enumerate(zip(str(ref.seq), str(aln_ref.seq)), start=1))

    mutations = _snps(bases)
    if mutations:
        log.info(
            f"Found {len(mutations)} additional mutations to add to every lineage: "
            f"{', '.join(mutations)}"
        )
    else:
        log.info("No additional mutations found to add to lineage paths.")
    return mutations
