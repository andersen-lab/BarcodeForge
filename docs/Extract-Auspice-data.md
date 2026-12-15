`extract-auspice-data` turns an Auspice JSON file, such as a Nextstrain build's, into a Newick tree and a table of the samples' attributes. With a lineage attribute, that gives the tree and lineages for [Usage](Usage#inputs).

```shell
barcodeforge extract-auspice-data auspice.json \
    --attributes clade_membership \
    --output-tree-path tree.nwk \
    --output-metadata-path metadata.tsv
```

`metadata.tsv` has a header, then one row per sample: `name`, then each attribute.

## Options

| Option | Default | |
|---|---|---|
| `--output-tree-path` | `tree.nwk` | Where to write the tree (Newick). |
| `--output-metadata-path` | `metadata.tsv` | Where to write the table (TSV). |
| `--attributes` | the root's attributes | An attribute to put in the table. Repeat it for more: `--attributes country --attributes date`. |
| `--include-internal-nodes` | off | Also put the tree's internal nodes in the table, not only its samples. |

Both Auspice v1 and v2 JSON files work. Without `--attributes`, the columns are the attributes found on the tree's root.

## From the table to `--lineages`

`--lineages` takes lineage, then sample, with no header. With one attribute, swap the columns, skip the header, and leave out samples with no lineage:

```shell
tail -n +2 metadata.tsv | awk -F'\t' -v OFS='\t' '$2 != "" {print $2, $1}' > lineages.tsv
```

The JSON has no sequences, so the alignment has to come from the build's other files.
