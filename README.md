# BarcodeForge

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.15654220.svg)](https://doi.org/10.5281/zenodo.15654220)

A CLI tool for generating pathogen-specific barcodes for Freyja.

## Installation

BarcodeForge requires **Python >= 3.11** (tested on 3.11–3.14).

### Conda (recommended)

BarcodeForge is available on [Bioconda](https://anaconda.org/bioconda/barcodeforge):

```
conda install bioconda::barcodeforge
```

### From source (GitHub)

Install the latest version directly from the GitHub repository:

```
pip install git+https://github.com/gp201/BarcodeForge.git
```

Or clone the repository and install it locally:

```
git clone https://github.com/gp201/BarcodeForge.git
cd BarcodeForge
pip install .
```

For development (includes test and formatting tools):

```
pip install -e ".[dev-requirements,test-requirements]"
```

### Additional dependencies

The following tools are required and must be installed separately via Conda
(from the `bioconda` and `conda-forge` channels):

```
conda install -c conda-forge -c bioconda usher ucsc-fatovcf
```

## Usage

Once installed, run the tool with:

```
barcodeforge --help
```

To enable tab completion for your shell, run `barcodeforge --install-completion` once and restart the shell.

For example, to generate a barcode:

```
barcodeforge barcode reference.fasta aligned.fasta tree.nwk lineages.tsv --threads 4 --prefix RSVa
```

The barcode's mutations are relative to the first file, the barcode reference. If the alignment was made against a different sequence, give that sequence with `--alignment-reference`. The barcode reference must then line up with the alignment's columns (its row, if it is in the alignment), and neither may have gaps, so a position is the same in both. To check a barcode reference, align it with `mafft --keeplength --add barcode_reference.fasta aligned.fasta`: its row should have no gaps and be identical to the sequence, so nothing was cut out.
