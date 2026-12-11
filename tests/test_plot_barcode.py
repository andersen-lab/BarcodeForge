import pandas as pd

from barcodeforge.plot_barcode import plot_barcode


def test_plot_barcode_writes_plot(tmp_path):
    barcode = pd.DataFrame(
        {"A1T": [1.0, 1.0, 0.0], "T4A": [1.0, 0.0, 0.0], "G333C": [0.0, 1.0, 1.0]},
        index=["L1", "L2", "L3"],
    )
    out = tmp_path / "plot.pdf"
    assert plot_barcode(barcode, str(out), chunk_size=-1)
    assert out.stat().st_size > 0


def test_plot_barcode_without_mutations_writes_nothing(tmp_path):
    barcode = pd.DataFrame({"A1T": [0.0]}, index=["L1"])
    out = tmp_path / "plot.pdf"
    assert not plot_barcode(barcode, str(out), chunk_size=100)
    assert not out.exists()
