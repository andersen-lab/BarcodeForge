## Summary

<!-- What does this PR change, and why? -->

Closes #

## Type of change

- [ ] Bug fix
- [ ] New feature
- [ ] Breaking change (CLI flags, output files or output format change)
- [ ] Docs, CI or maintenance

## Does this change the generated barcodes?

- [ ] No
- [ ] Yes: describe how, and update the `barcode.csv` of each case in `tests/data/rsv-a/` whose barcode changes, so CI's barcode jobs match. For each case, run the command in the "Make the barcode" step with that case's reference, and its `--alignment-reference` if it has one (the `barcode` job's matrix in `.github/workflows/python-test.yml` lists them), then convert its Feather output:
  `python -c 'import pandas as pd; pd.read_feather("RSVa-barcode.feather").set_index("index").rename_axis(None).to_csv("tests/data/rsv-a/<case>/barcode.csv")'`

## Testing

- [ ] `pytest` passes
- [ ] Tests added or updated for this change
- [ ] Other (describe):

## Checklist

- [ ] `ruff format .`, `ruff check .` and `ty check` pass
- [ ] README updated if the CLI or behaviour changed
- [ ] If releasing: version bumped in `barcodeforge/__init__.py` (`pyproject.toml` reads it from there)
