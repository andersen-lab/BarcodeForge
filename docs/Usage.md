## The command

```shell
barcodeforge barcode reference.fasta tree.nwk \
    --alignment aligned.fasta --lineages lineages.tsv \
    --threads 4 --prefix RSVa
```

This writes `RSVa-barcode.feather`, the barcode for Freyja. To start from an UShER `.pb` tree instead, see [Mutation-annotated trees](Mutation-annotated-trees).

## Inputs

| Input | What it is |
|---|---|
| `BARCODE_REFERENCE` | A FASTA file with one sequence. The barcode's mutations are relative to it. |
| `TREE` | A tree of the samples: Newick (`.nwk`, `.newick`), Nexus (`.nexus`), or an UShER mutation-annotated tree (`.pb`). Use `--tree-format` for other extensions. |
| `--alignment` | The samples' sequences, aligned to the barcode reference (or to `--alignment-reference`), as FASTA. The names must match the tree's tips. If the reference isn't the first sequence, BarcodeForge puts it first in a copy of the alignment. Required for Newick and Nexus trees. |
| `--lineages` | A tab-separated file with no header: lineage name, then sample name. Required for Newick and Nexus trees. |

> [!IMPORTANT]
> Call variants for Freyja against the barcode reference. The barcode's positions and bases are relative to it.

A `--lineages` file looks like this:

```tsv
A	MG642074
A.D.1	hRSV/A/Austria/MUW1451208/2021
A.D.1	RSV-A/human/USA/WA-S23312/2019
```

## Options

| Option | Default | |
|---|---|---|
| `-p`, `--prefix` | none | Put in front of every lineage name in the barcode: `RSVa-A.D.1`. |
| `-T`, `--threads` | 8 | Threads for `usher` and `matUtils`. |
| `-t`, `--tree-format` | from the extension | `newick`, `nexus` or `mat`. |
| `--alignment-reference` | the barcode reference | The sequence the alignment was made against, if it isn't the barcode reference. See [below](#the-barcode-reference-and-the-alignment-reference). |
| `-u`, `--usher-args` | none | More arguments for `usher`, quoted: `--usher-args '-U -l'`. |
| `-m`, `--matutils-overlap` | 0 | Passed to `matUtils annotate` as `--set-overlap`. |
| `-c`, `--plot-chunk-size` | 100 | Mutations per panel in the plot. `-1` puts them all in one. |

`--debug` goes before the command: `barcodeforge --debug barcode ...`. It shows each command BarcodeForge runs and the tools' full output.

## The barcode reference and the alignment reference

The barcode's mutations are relative to the barcode reference. The tree's mutations are numbered on the sequence the alignment was made against. Usually these are the same sequence, and there's nothing more to do.

If the alignment was made against a different sequence, give that sequence with `--alignment-reference`:

```shell
barcodeforge barcode my-reference.fasta tree.nwk \
    --alignment aligned.fasta --lineages lineages.tsv \
    --alignment-reference alignment-reference.fasta
```

The two references must then be the same length and numbered the same way, and neither may have gaps, so that a position means the same thing in both. BarcodeForge stops with an error if they aren't.

> [!TIP]
> To check a barcode reference before you start, align it to the alignment:
>
> ```shell
> mafft --keeplength --add my-reference.fasta aligned.fasta
> ```
>
> Its row should have no gaps and be identical to the sequence, so nothing was cut out.

<details>
<summary>How BarcodeForge joins the two references</summary>

BarcodeForge adds the mutations between the barcode reference and the tree's root to every lineage:

- If the barcode reference is a sample in the tree, they come from its path on the tree, reversed.
- If it isn't, BarcodeForge compares the two references position by position.

Only differences between A, C, G and T count; gaps, Ns and other ambiguous bases are skipped. CI checks all three cases: the barcode reference is the alignment reference, a sample in the tree, or neither.

</details>

## Outputs

| File | What it is |
|---|---|
| `PREFIX-barcode.feather` | The barcode: one row per lineage, one column per mutation (such as `A123G`), sorted by position. A value is 1 if the lineage has the mutation, else 0. The lineage names are in the `index` column. |
| `PREFIX-barcode_plot.pdf` | A plot of each lineage's mutations. Skipped if no lineage has any. |
| `auspice_tree.json` | The tree with its mutations and lineages, for [Auspice](https://auspice.us). |
| `barcodeforge_workdir/` | Intermediate files from each step, such as the VCF and the mutation-annotated tree. |

Without `--prefix`, the files are `barcode.feather` and `barcode_plot.pdf`. In lineage names, `_` becomes `-`.

To look at the barcode:

```shell
python -c 'import pandas as pd; print(pd.read_feather("RSVa-barcode.feather").set_index("index"))'
```

To use it, give it to Freyja with `--barcodes`:

```shell
freyja demix variants.tsv depths.tsv --barcodes RSVa-barcode.feather
```
