import logging
from collections import OrderedDict

import pandas as pd
import pytest
import typer
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from barcodeforge.ref_muts import (
    _compare_sequences,
    _construct_root_sequence,
    _derive_root_sequence,
    _extract_mutations,
    _load_sample_mutations,
    _parse_tree_paths,
    _reverse_mutations_to_root,
    _sanitize_mutation_data,
    process_and_reroot_lineages,
)

LINEAGE_PATHS = (
    "clade\tfrom_tree_root\nlineage1\tsampleA>geneX:T1C\nlineage2\tsampleB>geneY:G2A"
)


def test_load_sample_mutations(tmp_path):
    path = tmp_path / "muts.tsv"
    path.write_text("sampleA\tgene1:A123T,C456G\nsampleC\t")
    df = _load_sample_mutations(path)
    assert list(df["sample"]) == ["sampleA", "sampleC"]
    assert df.loc[0, "mutations"] == "gene1:A123T,C456G"
    assert pd.isnull(df.loc[1, "mutations"])


@pytest.mark.parametrize(
    "sample, expected",
    [
        ({"mutations": "gene1:A123T,C456G"}, {"gene1": ["A123T", "C456G"]}),
        ({"mutations": ""}, {}),
        ({"mutations": None}, {}),
        ({}, {}),
    ],
)
def test_extract_mutations(sample, expected):
    assert _extract_mutations(sample) == expected


def test_reverse_mutations_to_root():
    # A1G: the tip has G where the root had A.
    muts = OrderedDict([("gene1", ["A1G", "C2T"])])
    assert _reverse_mutations_to_root(muts) == {
        1: {"base": "G", "mut": "A"},
        2: {"base": "T", "mut": "C"},
    }
    assert _reverse_mutations_to_root(OrderedDict()) == {}


def test_construct_root_sequence():
    tip = SeqRecord(Seq("GATTACA"), id="tip")
    root_muts = {1: {"base": "G", "mut": "A"}, 3: {"base": "T", "mut": "C"}}
    assert str(_construct_root_sequence(root_muts, tip).seq) == "AACTACA"


def test_compare_sequences():
    ref = SeqRecord(Seq("ACGTACGT"), id="ref")
    assert _compare_sequences(ref, "GCGTCCGT") == {
        1: {"ref": "A", "root": "G"},
        5: {"ref": "A", "root": "C"},
    }


def test_derive_root_sequence():
    seqs = [SeqRecord(Seq(s), id=s) for s in ("AGTC", "AGCC", "AATC")]
    assert _derive_root_sequence(seqs) == "AGTC"  # majority at each position
    with pytest.raises(typer.Exit):
        _derive_root_sequence([])


def test_sanitize_mutation_data():
    muts = {
        1: {"ref": "A", "root": "T"},
        2: {"ref": "C", "root": "-"},  # deletion
        3: {"ref": "-", "root": "G"},  # insertion
        4: {"ref": "C", "root": "C"},  # reversion
    }
    assert _sanitize_mutation_data(muts) == {1: {"ref": "A", "root": "T"}}


def test_parse_tree_paths():
    df = pd.DataFrame({"clade": ["c1"], "from_tree_root": ["nodeA nodeB"]})
    assert _parse_tree_paths(df).loc["c1", "from_tree_root"] == ["nodeA", "nodeB"]


def _reroot(tmp_path, muts, seqs):
    """Runs process_and_reroot_lineages on a 10-base all-A reference."""
    for name, text in {
        "muts.tsv": muts,
        "seqs.fasta": seqs,
        "ref.fasta": ">ref_genome\nAAAAAAAAAA",
        "paths.tsv": LINEAGE_PATHS,
    }.items():
        (tmp_path / name).write_text(text)
    process_and_reroot_lineages(
        sample_muts_path=str(tmp_path / "muts.tsv"),
        reference_fasta_path=str(tmp_path / "ref.fasta"),
        sequences_fasta_path=str(tmp_path / "seqs.fasta"),
        input_lineage_paths_path=str(tmp_path / "paths.tsv"),
        output_additional_muts_path=str(tmp_path / "additional.tsv"),
        output_rerooted_lineage_paths_path=str(tmp_path / "rerooted.tsv"),
    )
    return (
        pd.read_csv(tmp_path / "additional.tsv", sep="\t"),
        pd.read_csv(tmp_path / "rerooted.tsv", sep="\t"),
    )


def test_process_and_reroot_lineages_with_reference_in_mutations(tmp_path):
    # The reference's own mutations (A1T) are reversed onto the lineage paths.
    additional, rerooted = _reroot(
        tmp_path,
        "ref_genome\tgeneX:A1T\nsampleA\tgene1:A2G\n",
        ">sampleA\nATAAAAAGAA",
    )
    assert additional.to_dict("records") == [{"position": 1, "ref": "T", "root": "A"}]
    assert "T1A" in rerooted.loc[0, "from_tree_root"]


def test_process_and_reroot_lineages_infers_root(tmp_path, caplog):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    # sampleMissing is not in the FASTA. The inferred root is all A, the same
    # as the reference, so there are no additional mutations.
    additional, rerooted = _reroot(
        tmp_path,
        "sampleA\tgene1:A2T,A7G\nsampleB\tgene1:A6G\nsampleMissing\tgene1:C1G",
        ">sampleA\nATAAAAAGAA\n>sampleB\nAAAAAAGAAA",
    )
    assert additional.empty
    pd.testing.assert_frame_equal(
        rerooted, pd.read_csv(tmp_path / "paths.tsv", sep="\t")
    )
    log = [(r.levelname, r.getMessage()) for r in caplog.records]
    assert (
        "WARNING",
        "1 out of 3 samples (33.3%) were not found in the FASTA file.",
    ) in log
    assert (
        "WARNING",
        "Reference ref_genome not present in sample mutations file. Inferring root sequence.",
    ) in log
    assert ("DEBUG", "Sample sampleMissing not found in FASTA file. Skipping.") in log
