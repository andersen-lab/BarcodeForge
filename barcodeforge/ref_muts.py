import logging
import re
from collections import OrderedDict

import pandas as pd
import typer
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


def _construct_root_sequence(root_muts, seq):
    """Generate the root sequence."""
    for key, value in root_muts.items():
        seq.seq = seq.seq[: int(key) - 1] + value["mut"] + seq.seq[int(key) :]
    return seq


def _compare_sequences(ref, root):
    """Compare the root sequence to the mutated sequence."""
    additional_muts = {}
    for i, nuc in enumerate(
        zip(
            ref.seq,
            root,
        )
    ):
        ref_nuc = nuc[0]
        root_nuc = nuc[1]
        if (
            ref_nuc.upper() != root_nuc.upper()
            and ref_nuc.upper() != "N"
            and root_nuc.upper() != "N"
        ):
            additional_muts[i + 1] = {"ref": ref_nuc.upper(), "root": root_nuc.upper()}
    return additional_muts


# generate a consensus root sequence
def _derive_root_sequence(root_seqs):
    """Generate a consensus root sequence."""
    if not root_seqs:
        log.error(
            "Cannot infer a root sequence: none of the samples in the mutations "
            "file were found in the alignment FASTA."
        )
        raise typer.Exit(1)
    # for each position in the sequence get the most common nucleotide and add it to the consensus sequence
    consensus_root = ""
    for i in range(len(root_seqs[0].seq)):
        nucs = [seq.seq[i] for seq in root_seqs]
        candidates = [x for x in nucs if x.upper() in ["A", "T", "C", "G"]]
        if not candidates:
            candidates = nucs
        consensus_root += max(sorted(set(candidates)), key=candidates.count)
    return consensus_root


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
    sample_paths_path: str, reference_fasta_path: str, alignment_path: str
) -> list[str]:
    """Finds the SNPs between the reference and the tree's root, such as ["T1A"]
    (reference base, position, root base). Every lineage's path from the root needs
    them to be a path from the reference.

    If the reference is a sample in `sample_paths_path` (`matUtils extract -S`), the
    root comes from reversing its path. Otherwise the root is the consensus of the
    samples' sequences in the alignment, each with its path reversed. Indels, and
    positions where either base is N, are left out.

    Exits if the root has to be inferred and no sample is in the alignment.
    """
    sample_muts_df = _load_sample_mutations(sample_paths_path)
    seqs = SeqIO.to_dict(SeqIO.parse(alignment_path, "fasta"))
    ref = SeqIO.read(reference_fasta_path, "fasta")

    sample_ids = set(sample_muts_df["sample"])
    missing_count = len(sample_ids - set(seqs.keys()))
    if missing_count:
        total_count = len(sample_ids)
        log.warning(
            f"{missing_count} out of {total_count} samples ({missing_count / total_count:.1%}) were not found in the FASTA file."
        )

    # if reference in the sample mutations file, use that as the root
    if sample_muts_df[sample_muts_df["sample"] == ref.id].shape[0] > 0:
        log.debug(f"Reference {ref.id} is present in sample mutations file.")
        reversed_muts = _reverse_mutations_to_root(
            _extract_mutations(
                sample_muts_df[sample_muts_df["sample"] == ref.id].iloc[0]
            )
        )
        # "base" is the reference's base and "mut" the root's.
        additional_muts = {
            pos: {"ref": m["base"], "root": m["mut"]}
            for pos, m in reversed_muts.items()
        }
        log.debug(
            f"Additional mutations derived from reference {ref.id}: {additional_muts}"
        )
    # else generate the root sequence
    else:
        log.warning(
            f"Reference {ref.id} not present in sample mutations file. Inferring root sequence."
        )
        # Pre‑filter samples with non‑null mutations
        valid = sample_muts_df.loc[
            sample_muts_df["mutations"].notnull(), ["sample", "mutations"]
        ]
        root_seqs = []

        for sample_id, muts_str in valid.itertuples(index=False, name=None):
            # build root mutations and fetch the sequence by direct dict lookup
            root_muts = _reverse_mutations_to_root(
                _extract_mutations({"mutations": muts_str})
            )
            seq = seqs.get(sample_id, None)
            if seq is None:
                # The warning above already gives the count.
                log.debug(f"Sample {sample_id} not found in FASTA file. Skipping.")
                continue
            root_seqs.append(_construct_root_sequence(root_muts, seq))

        root = _derive_root_sequence(root_seqs)
        additional_muts = _compare_sequences(ref, root)

    additional_muts = _sanitize_mutation_data(additional_muts)
    mutations = [f"{m['ref']}{pos}{m['root']}" for pos, m in additional_muts.items()]
    if mutations:
        log.info(
            f"Found {len(mutations)} additional mutations to add to every lineage: "
            f"{', '.join(mutations)}"
        )
    else:
        log.warning("No additional mutations found to add to lineage paths.")
    return mutations
