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
- [ ] Yes: describe how, and update `barcodeforge/assets/RSVa-barcode.csv` so the end-to-end test in CI matches. Run the `barcodeforge barcode` command from CI's "Run barcode generation test" step, then convert its Feather output:
  `python -c 'import pandas as pd; pd.read_feather("RSVa-barcode.feather").set_index("index").rename_axis(None).to_csv("barcodeforge/assets/RSVa-barcode.csv")'`

## Testing

- [ ] `pytest` passes
- [ ] Tests added or updated for this change
- [ ] Other (describe):

## Checklist

- [ ] `ruff format .`, `ruff check .` and `ty check` pass
- [ ] README updated if the CLI or behaviour changed
- [ ] If releasing: version bumped in `barcodeforge/__init__.py` (`pyproject.toml` reads it from there)
