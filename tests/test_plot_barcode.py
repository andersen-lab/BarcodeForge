import pandas as pd

from barcodeforge.plot_barcode import create_barcode_visualization


def test_create_barcode_visualization_writes_plot(tmp_path):
    barcode = pd.DataFrame(
        {
            "Lineage": ["L1", "L1", "L2", "L2", "L3", "L3", "L1", "L2"],
            "Mutation": ["A1T", "C22G", "A1T", "G333C", "C22G", "G333C", "T4A", "T4A"],
            "z": [1, 0, 1, 1, 0, 1, 1, 0],  # z=0 rows are left out
        }
    )
    out = tmp_path / "plot.png"
    assert create_barcode_visualization(barcode, chunk_size=-1, output_path=str(out))
    assert out.stat().st_size > 0
