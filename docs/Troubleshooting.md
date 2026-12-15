Find the message BarcodeForge printed below, and open it for the cause and the fix. `...` stands for the parts that vary.

> [!TIP]
> Run with `--debug` (`barcodeforge --debug barcode ...`) to see each command BarcodeForge runs and the tools' full output.

## Inputs

<details>
<summary><code>--alignment is required with a newick tree.</code> (or <code>--lineages</code>, or <code>nexus</code>)</summary>

Newick and Nexus trees need both. Only a [mutation-annotated tree](Mutation-annotated-trees) can go without them.

</details>

<details>
<summary><code>Unknown tree format for file '...'. Extension '...' is not recognized.</code></summary>

The extension isn't `.nwk`, `.newick`, `.nexus` or `.pb`. Give the format with `--tree-format`.

</details>

<details>
<summary><code>'...': .pb.gz isn't supported. Use an uncompressed .pb.</code></summary>

Unpack it with `gunzip -k tree.pb.gz`.

</details>

<details>
<summary><code>Could not read '...' as a newick tree.</code></summary>

The file isn't valid Newick (or Nexus), or `--tree-format` is wrong.

</details>

## References

<details>
<summary><code>The barcode reference '...' must contain exactly one sequence</code> (or <code>The alignment reference</code>)</summary>

The FASTA file is empty or has more than one sequence. Keep only the reference.

</details>

<details>
<summary><code>The barcode reference '...' has gaps. Positions would differ between the two references.</code> (or <code>The alignment reference</code>)</summary>

With `--alignment-reference`, positions are compared directly between the two files, so neither may have gaps. Use the sequences themselves, not rows copied out of an alignment.

</details>

<details>
<summary><code>The barcode reference '...' is ... long, and the alignment reference '...' is .... They must be the same length, numbered the same way.</code></summary>

The two references don't line up. See [the barcode reference and the alignment reference](Usage#the-barcode-reference-and-the-alignment-reference) for how to check one with `mafft --keeplength`.

</details>

## The alignment

<details>
<summary><code>Alignment file '...' contains no sequences.</code></summary>

The `--alignment` file is empty, or isn't FASTA.

</details>

<details>
<summary><code>Cannot add the reference genome '...' to the alignment: its length (...) does not match the aligned sequence length (...).</code></summary>

The reference isn't in the alignment, and it's a different length, so it can't be added. Use the sequence the alignment was made against, or give it with `--alignment-reference`.

</details>

<details>
<summary><code>The alignment has more than one sequence named '...'.</code></summary>

Rename or remove the duplicates.

</details>

<details>
<summary><code>The alignment's '...' and the one in ... are different sequences (gaps and case aside). Give them different headers.</code></summary>

A reference file and an alignment row share a name but not a sequence. BarcodeForge can't tell which one the name means. Rename one of them.

</details>

## Tools

<details>
<summary><code>Error running faToVcf: faToVcf command not found.</code> (or <code>usher</code>, <code>matUtils</code>)</summary>

Install them: see [Installation](Installation#usher-and-fatovcf).

</details>

<details>
<summary><code>Error running USHER: usher exited with status ...</code> (or another tool)</summary>

The tool failed. Its last lines of output follow the message; `--debug` shows all of them.

</details>

## Lineages

<details>
<summary><code>The tree has ... sets of lineage annotations, and a barcode needs one.</code></summary>

A mutation-annotated tree carries more than one set of lineage names. Pass the ones to use with `--lineages`. `barcodeforge_workdir/sample_clades.tsv` lists each sample's lineage in every set.

</details>

<details>
<summary><code>matUtils found no lineages on the tree.</code></summary>

- **With `--lineages`:** none of the file's sample names are in the tree. Check that they match the tree's tip names exactly, and that the file is lineage, then sample.
- **Without `--lineages`:** the mutation-annotated tree has no lineage annotations. Pass `--lineages`.

</details>

<details>
<summary><code>The tree's mutations don't start from the barcode reference's bases at ... positions</code></summary>

A mutation-annotated tree was built on a different reference from the barcode reference. Give the reference it was built on with `--alignment-reference`.

</details>

## Building the barcode

<details>
<summary><code>Position ... has multiple reference alleles</code></summary>

The lineages' mutations at that position don't trace back to one reference base, so the barcode can't be written. Please [open an issue](https://github.com/andersen-lab/BarcodeForge/issues) with the inputs.

</details>

<details>
<summary><code>Position ... has multiple alternative alleles in lineages</code></summary>

A lineage has two different mutations at one position, even after combining its mutations. Please [open an issue](https://github.com/andersen-lab/BarcodeForge/issues) with the inputs.

</details>

## Warnings

<details>
<summary><code>No plottable mutations found; skipping barcode plot.</code></summary>

No lineage has a mutation, so there is nothing to plot. The barcode is still written.

</details>

<details>
<summary><code>--alignment isn't used with a mutation-annotated tree. Skipping it.</code> (or <code>--usher-args</code>), <code>--matutils-overlap is only used with --lineages. Skipping it.</code></summary>

Harmless: BarcodeForge carries on without it. See [ignored options](Mutation-annotated-trees#ignored-options).

</details>
