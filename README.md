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
barcodeforge barcode reference.fasta tree.nwk --alignment aligned.fasta --lineages lineages.tsv --threads 4 --prefix RSVa
```

`--alignment` and `--lineages` are required for Newick and Nexus trees.

The barcode's mutations are relative to the first file, the barcode reference. If the alignment was made against a different sequence, give that sequence with `--alignment-reference`. The barcode reference must then be as long, numbered the same way, and neither may have gaps, so a position is the same in both. To check a barcode reference, align it with `mafft --keeplength --add barcode_reference.fasta aligned.fasta`: its row should have no gaps and be identical to the sequence, so nothing was cut out.

### From an UShER mutation-annotated tree

A mutation-annotated tree (`.pb`, or `--tree-format mat`; a compressed `.pb.gz` isn't supported) already has its samples placed, so BarcodeForge skips faToVcf and usher, and needs no alignment:

```
barcodeforge barcode reference.fasta tree.pb --prefix RSVa
```

The tree's lineage annotations are used as they are. To replace them, or if the tree has more than one set (like the public SARS-CoV-2 tree's Nextstrain clades and Pango lineages), pass `--lineages lineages.tsv`. If the tree wasn't built on the barcode reference, give the sequence it was built on with `--alignment-reference`, as for an alignment. BarcodeForge stops with an error if the tree's mutations don't start from the barcode reference's bases.
