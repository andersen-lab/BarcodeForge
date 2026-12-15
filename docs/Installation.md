BarcodeForge needs **Python 3.11 or newer** (tested on 3.11 to 3.14).

> [!IMPORTANT]
> The `barcode` command also runs `usher`, `matUtils` and `faToVcf`, which aren't Python packages. Install them too: see [UShER and faToVcf](#usher-and-fatovcf).

## Conda (recommended)

BarcodeForge is on [Bioconda](https://anaconda.org/bioconda/barcodeforge):

```shell
conda install bioconda::barcodeforge
```

## From source

The latest version, from GitHub:

```shell
pip install git+https://github.com/andersen-lab/BarcodeForge.git
```

Or from a clone:

```shell
git clone https://github.com/andersen-lab/BarcodeForge.git
cd BarcodeForge
pip install .
```

<details>
<summary>For development</summary>

Install it editable, with the test and formatting tools:

```shell
pip install -e ".[dev-requirements,test-requirements]"
```

</details>

## UShER and faToVcf

Install them from the `bioconda` and `conda-forge` channels:

```shell
conda install -c conda-forge -c bioconda usher ucsc-fatovcf
```

`matUtils` comes with `usher`. A [mutation-annotated tree](Mutation-annotated-trees) only needs `matUtils`.

## Check the install

```shell
barcodeforge --version
barcodeforge barcode --help
```

For tab completion, run `barcodeforge --install-completion` once and restart the shell.
