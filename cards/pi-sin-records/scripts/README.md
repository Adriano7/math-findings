# Scripts

The scripts are copied unchanged from the working repository; their sha256 values are in
`../MANIFEST.sha256`. Run them from the card directory, so the paths `MDs/40-agents/lab/...` they use
resolve to the data shipped here.

- `lab_pi_sin_records.py`: Scan |sin n| for all n <= N: records of min |sin n| and Flint-Hills partial sums (measurement).
- `pi_flint_hills_lower_bound.py`: A lower bound for the Flint-Hills sum from computed terms only, against OEIS A400905.
- `pi_flint_hills_tail.py`: Tail of the Flint-Hills series above 10^10 from the full model B, against OEIS A400905 (after the fact).
- `pi_sin_records_external.py`: Flint-Hills partial sums from the scan against values published by others, and the rounding of the scan.
- `pi_sin_records_predict.py`: Records of min |sin n| and the Flint-Hills series from the continued fraction of pi (no scan).
- `pi_sin_records_saturation.py`: Saturation of the near-multiples model for the Flint-Hills decade sums: larger candidate sets against the scan.
- `publish_verify.py`: Verify a published card: file checksums, external files and reproduced results (standard library only).

Docstrings and comments refer to internal working notes that are not published: `MDs/30-insights/`.
"The entry" is the working note a script was written for. Some docstrings describe the order of our
work ("blind test", commit ids). That is a record of how we worked, not evidence for the claims. The
evidence is on the card: agreement with data published by others, model constants that are derived
rather than fitted, and results that reproduce from these scripts.

Polish headings quoted in docstrings: "Co już widzieliśmy przed commitem" means "What we had already seen before the commit".
