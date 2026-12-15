import pytest
import typer

from barcodeforge.mat import check_one_annotation_set


def test_one_annotation_set(tmp_path, caplog):
    path = tmp_path / "sample_clades.tsv"
    path.write_text("sample\tannotation_1\ns1\tL1\n")
    check_one_annotation_set(str(path))
    assert not caplog.records


def test_two_annotation_sets(tmp_path, caplog):
    path = tmp_path / "sample_clades.tsv"
    path.write_text("sample\tannotation_1\tannotation_2\ns1\tL1\tX1\n")
    with pytest.raises(typer.Exit):
        check_one_annotation_set(str(path))
    assert "The tree has 2 sets of lineage annotations" in caplog.text
