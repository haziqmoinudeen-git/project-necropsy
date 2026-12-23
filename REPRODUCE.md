# Reproduction

Use Python 3.12 (reference version 3.12.7), base R 4.4.2 for the regression, and curl for range acquisition. The core calculations use NumPy, pandas and SciPy. Figure regeneration uses Matplotlib.

```sh
python -m pip install -r requirements.txt
bash scripts/reproduce.sh fast
bash scripts/reproduce.sh figures
```

FAST checks the curated evidence and file digests offline. FIGURES regenerates the twelve figure sets from the included tables. Floating point and rendering can vary with library and font versions. For deterministic figure output use the pinned environment.

FULL uses Nature Supplementary Data 1–3 and retrieves selected members of Figshare deposit 24428659 via HTTP byte ranges. Use a temporary input and result directory outside the checkout.

```sh
mkdir -p /tmp/necropsy-inputs
python scripts/acquisition/modules.py /tmp/necropsy-inputs/definitions.tsv --academic
bash scripts/reproduce.sh full /tmp/necropsy-inputs /tmp/necropsy-results
```

The KEGG command is intended for authorised academic use. Alternatively supply a local TSV with columns `module` and `definition` matching the [snapshot fingerprints](data/manifests/kegg-definition-fingerprints.tsv). The published database build remains unidentified. Changes in the live API can prevent exact recovery of the audit snapshot. Retrieval and calculations involving the 122.5 GiB Bristol archive, NEXUS and absolute-dating posteriors are outside this reproduction. Compare new numeric outputs within the tolerances in [the verification table](evidence/verification-results.tsv).
