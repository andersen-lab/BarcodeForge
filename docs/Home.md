BarcodeForge makes pathogen-specific barcodes for [Freyja](https://github.com/andersen-lab/Freyja). A barcode is a table of lineages and the mutations that define each one, relative to a reference sequence. Freyja uses it to estimate how much of each lineage is in a sample.

BarcodeForge builds the barcode from a phylogenetic tree of the pathogen and a list of which samples belong to which lineage. UShER's `matUtils` finds each lineage's mutations on the tree, and BarcodeForge writes them relative to the reference you choose.

> [!NOTE]
> These pages describe the development version on `main`. BarcodeForge 1.x, the release on Bioconda, takes the alignment and lineages as positional arguments (`barcodeforge barcode reference.fasta aligned.fasta tree.nwk lineages.tsv`) and doesn't accept mutation-annotated trees. Its `extract-auspice-data` options use underscores, such as `--output_tree_path`.

## Pages

| Page | |
|---|---|
| [Installation](Installation) | Conda, pip, and the UShER tools |
| [Usage](Usage) | The inputs, the command, and what it writes |
| [Mutation-annotated trees](Mutation-annotated-trees) | Starting from an UShER `.pb` tree |
| [Extract Auspice data](Extract-Auspice-data) | A tree and lineages from a Nextstrain build |
| [Troubleshooting](Troubleshooting) | Error messages and what to do about them |

## Citing

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.15654220.svg)](https://doi.org/10.5281/zenodo.15654220)
