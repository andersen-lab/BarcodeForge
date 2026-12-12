import logging

import pytest
import typer

from barcodeforge.ref_muts import root_mutations

REFERENCE = ">ref_genome_id\nAGCTAGCTAGCTAGCT"
ALIGNMENT = (
    ">seq1\nAGCTAGCTAGCTAGCT\n>seq2\nAGCTAGCTAGCTCGCT\n>seq3\nAGCTAGCTAGCTAGGT\n"
)


def _root_mutations(tmp_path, sample_paths, alignment=ALIGNMENT):
    """Runs root_mutations on a samplePaths.txt (in `matUtils extract -S` format)."""
    files = {
        "samplePaths.txt": sample_paths,
        "reference.fasta": REFERENCE,
        "alignment.fasta": alignment,
    }
    for name, text in files.items():
        (tmp_path / name).write_text(text)
    return root_mutations(*(str(tmp_path / name) for name in files))


@pytest.mark.parametrize(
    "sample_paths, alignment, expected",
    [
        # The reference is a sample: its path from the root, reversed.
        (
            "seq1\tnode_1:A1T \nref_genome_id\tnode_1:A1T,C7T \n",
            ALIGNMENT,
            ["T1A", "T7C"],
        ),
        # A mutation and its reversion on the reference's path cancel out.
        ("ref_genome_id\tnode_1:A1T ref_genome_id:T1A \n", ALIGNMENT, []),
        # The reference isn't a sample: the root is the consensus of the samples
        # with their paths reversed, here G at 16.
        (
            (
                "seq1\tnode_1:G16T seq1:A9C \nseq2\tnode_1:G16T node_2:A13C \n"
                "seq3\tnode_1:G16T node_3:C15G \n"
            ),
            ALIGNMENT,
            ["T16G"],
        ),
        # Indels (the - at 3) and Ns (at 9) are left out.
        (
            "seq1\tnode_1:G16T \nseq2\tnode_1:G16T \n",
            ">seq1\nAG-TAGCTNGCTAGCT\n>seq2\nAG-TAGCTNGCTAGCT\n",
            ["T16G"],
        ),
        ("seq1\tnode_1:A9C \n", ALIGNMENT, []),
    ],
)
def test_root_mutations(tmp_path, sample_paths, alignment, expected):
    assert _root_mutations(tmp_path, sample_paths, alignment) == expected


def test_root_mutations_logs_missing_samples(tmp_path, caplog):
    caplog.set_level(logging.DEBUG, logger="barcodeforge")
    sample_paths = "seq1\tnode_1:G16T \nmissing\tnode_1:G16T \n"
    assert _root_mutations(tmp_path, sample_paths) == ["T16G"]
    log = [(r.levelname, r.getMessage()) for r in caplog.records]
    assert (
        "WARNING",
        "1 out of 2 samples (50.0%) were not found in the FASTA file.",
    ) in log
    assert (
        "WARNING",
        "Reference ref_genome_id not present in sample mutations file. Inferring root sequence.",
    ) in log
    assert ("DEBUG", "Sample missing not found in FASTA file. Skipping.") in log
    assert (
        "INFO",
        "Found 1 additional mutations to add to every lineage: T16G",
    ) in log


def test_root_mutations_exits_without_samples_in_alignment(tmp_path, caplog):
    with pytest.raises(typer.Exit):
        _root_mutations(tmp_path, "other\tnode_1:A9C \n")
    assert "none of the samples in the mutations file were found" in caplog.text
