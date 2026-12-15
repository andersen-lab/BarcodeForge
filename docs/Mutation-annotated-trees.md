An UShER mutation-annotated tree (`.pb`) already has its mutations on the tree, so BarcodeForge skips `faToVcf` and `usher` and goes straight to `matUtils`. It needs no alignment:

```shell
barcodeforge barcode reference.fasta tree.pb --prefix RSVa
```

Use `--tree-format mat` if the file doesn't end in `.pb`. A compressed `.pb.gz` isn't supported; unpack it first with `gunzip -k tree.pb.gz`.

## Lineages

Without `--lineages`, BarcodeForge uses the lineage annotations already on the tree. A tree can carry more than one set of them; the public SARS-CoV-2 tree has both Nextstrain clades and Pango lineages. A barcode needs one set, so BarcodeForge stops with an error if the tree has more. Pass `--lineages` to choose.

With `--lineages` (the same headerless TSV as in [Usage](Usage#inputs)), the tree's own annotations are replaced. `--matutils-overlap` only applies then.

## Reference

The barcode reference has the same job as in [Usage](Usage#the-barcode-reference-and-the-alignment-reference). If the tree wasn't built on the barcode reference, give the sequence it was built on with `--alignment-reference`. The two must be the same length and numbered the same way, with no gaps.

> [!WARNING]
> The barcode reference must have no gaps, even without `--alignment-reference`. There is no alignment, so positions are counted straight along its sequence, and BarcodeForge doesn't check for gaps here.

BarcodeForge checks that the tree's mutations start from the barcode reference's bases, and stops with an error if they don't. The check only covers positions where some lineage has a mutation, so a reference that differs from the tree's only at other positions gets through.

## Ignored options

| Option | |
|---|---|
| `--alignment` | Not used: the tree already has its mutations. |
| `--usher-args` | Not used: `usher` doesn't run. |
| `--matutils-overlap` | Only used with `--lineages`. |

BarcodeForge warns about each one and carries on.

## Large trees

BarcodeForge asks `matUtils extract` for every sample's path and the whole tree as Auspice JSON. On a tree with millions of samples, such as the public SARS-CoV-2 tree, that takes a long time and a lot of memory and disk. Extract the samples you need into a smaller tree first:

```shell
matUtils extract -i big.pb -s samples.txt -o tree.pb
```

`samples.txt` lists one sample name per line.
