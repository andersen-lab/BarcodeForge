import logging

import pytest

from barcodeforge.ref_muts import root_mutations

REFERENCE = ">ref_genome_id\nAGCTAGCTAGCTAGCT"
# The sequence the tree's mutations are numbered on. It has C at 13 and G at 16.
ALIGNMENT_REFERENCE = ">aln_ref\nAGCTAGCTAGCTCGCG"
# The barcode reference isn't a sample in this tree.
OTHER_SAMPLES = "seq1\tnode_1:G16T seq1:A9C \n"


def _root_mutations(
    tmp_path, sample_paths, alignment_reference=ALIGNMENT_REFERENCE, reference=REFERENCE
):
    """Runs root_mutations on a samplePaths.txt (in `matUtils extract -S` format)."""
    files = {
        "samplePaths.txt": sample_paths,
        "reference.fasta": reference,
        "alignment_reference.fasta": alignment_reference,
    }
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    return root_mutations(*(str(tmp_path / name) for name in files))


@pytest.mark.parametrize(
    "sample_paths, alignment_reference, expected",
    [
        # The barcode reference is a sample: its path from the root, reversed.
        (
            "seq1\tnode_1:A1T \nref_genome_id\tnode_1:A1T,C7T \n",
            ALIGNMENT_REFERENCE,
            ["T1A", "T7C"],
        ),
        # An ambiguous base on its path (R at 1) is left out, as when comparing.
        (
            "ref_genome_id\tnode_1:R1T,C7T \n",
            ALIGNMENT_REFERENCE,
            ["T7C"],
        ),
        # A mutation and its reversion on its path cancel out.
        ("ref_genome_id\tnode_1:A1T ref_genome_id:T1A \n", ALIGNMENT_REFERENCE, []),
        # It isn't a sample: it's compared with the alignment reference.
        (OTHER_SAMPLES, ALIGNMENT_REFERENCE, ["A13C", "T16G"]),
        # Positions where either base isn't A, C, G or T (N at 2, - at 4, R at 13)
        # are left out; lowercase is the same base.
        (OTHER_SAMPLES, ">aln_ref\naNC-AGCTAGCTRGCG", ["T16G"]),
        # The alignment reference is the barcode reference: nothing to add.
        (OTHER_SAMPLES, REFERENCE, []),
    ],
)
def test_root_mutations(tmp_path, sample_paths, alignment_reference, expected):
    assert _root_mutations(tmp_path, sample_paths, alignment_reference) == expected


def test_root_mutations_skips_ambiguous_barcode_reference_bases(tmp_path):
    # R (A or G) at 16 isn't a mutation to G.
    reference = ">ref_genome_id\nAGCTAGCTAGCTAGCR"
    assert _root_mutations(tmp_path, OTHER_SAMPLES, reference=reference) == ["A13C"]


@pytest.mark.parametrize(
    "sample_paths, logged",
    [
        (
            "ref_genome_id\tnode_1:A1T \n",
            ("DEBUG", "Reference ref_genome_id is present in sample mutations file."),
        ),
        (
            OTHER_SAMPLES,
            (
                "INFO",
                (
                    "Barcode reference ref_genome_id isn't a sample in the tree, so it's "
                    "compared with aln_ref, the sequence the tree's mutations are "
                    "numbered on."
                ),
            ),
        ),
    ],
)
def test_root_mutations_logs_how(tmp_path, caplog, sample_paths, logged):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    _root_mutations(tmp_path, sample_paths)
    log = [(r.levelname, r.getMessage()) for r in caplog.records]
    assert logged in log


def test_root_mutations_logs_the_mutations(tmp_path, caplog):
    caplog.set_level(logging.INFO, logger="barcodeforge")
    _root_mutations(tmp_path, OTHER_SAMPLES)
    assert "Found 2 additional mutations to add to every lineage: A13C, T16G" in (
        caplog.messages
    )


def test_root_mutations_reads_no_alignment_reference_if_reference_is_a_sample(tmp_path):
    # Reading this empty alignment reference would raise, but it isn't needed.
    sample_paths = "ref_genome_id\tnode_1:A1T \n"
    assert _root_mutations(tmp_path, sample_paths, "") == ["T1A"]
