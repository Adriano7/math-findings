# Scripts

The scripts are copied unchanged from the working repository; their sha256 values are in
`../MANIFEST.sha256`. Run them from the card directory, so the paths `MDs/40-agents/lab/...` they use
resolve to the data shipped here.

- `lab_closure_single.py`: Single-number response functions for the closure blind test (MDs/30-insights/observations/small-primes-closure.md).
- `lab_stormer_increments.py`: Smooth twins sorted by their largest prime, against the grid-model increments (measurement).
- `lab_stormer_largest_known.py`: Largest known smooth twins for B = 211..541 against the pair model on a grid (measurement).
- `lab_stormer_records.py`: Largest smooth twins against Poisson order statistics of the S_pair tail (measurement).
- `lab_stormer_tail_dispersion.py`: Dispersion index of smooth twins in disjoint far-tail cells against the nested Poisson null (measurement).
- `lab_stormer_tail_grid.py`: Largest smooth twins against the far tail of the pair model on a grid (measurement).
- `lab_stormer_tail_large_factors.py`: Large prime factors of far-tail smooth twins against the pair model on a grid (measurement).
- `lab_stormer_tail_pell.py`: Square part of x(x + 1) for the largest smooth twins against the pair model on a grid (measurement).
- `lab_twin_smooth_chm2.py`: CHM lists of smooth twins with timing and full output (new version of lab_twin_smooth_chm.py).
- `lab_twin_smooth_ht.py`: Hildebrand-Tenenbaum predictions of the twin-smooth factor S for pairs n, n + h.
- `lab_twin_smooth_pair_test.py`: Pair measurement for the pair-saddle blind test (MDs/30-insights/observations/twin-smooth-pair-saddle.md).
- `labcore.py`: Shared compiled kernels for the numerical lab (scripts/lab_*.py), see MDs/00-system/2026-10-10-lab-speedup.md.
- `publish_verify.py`: Verify a published card: file checksums, external files and reproduced results (standard library only).
- `stormer_counts_grid_predict.py`: Pair-model predictions on a grid for the number of B-smooth twins, B = 211..541 (no data).
- `stormer_counts_split.py`: Complete lists against the pair model on the part above 10^10, B = 97..199, and the growth ratio c(s) (no new model run).
- `stormer_increments_predict.py`: Pair-model predictions for N(p_k) - N(p_(k-1)) and the size of the new pairs (no data).
- `stormer_largest_known_predict.py`: Null distribution for the largest known smooth twins, B = 211..541, under the pair model on a grid (no data).
- `stormer_predict.py`: Predictions for the Størmer blind test (MDs/30-insights/observations/stormer-counts.md).
- `stormer_records_predict.py`: Order-statistics predictions for the largest B-smooth twins (no new data).
- `stormer_tail_dispersion_predict.py`: Null distribution of the dispersion index of smooth twins in the far tail (no data).
- `stormer_tail_grid_predict.py`: Far tail of the largest B-smooth twins under the pair model on a grid (no data).
- `stormer_tail_large_factors_predict.py`: Number of large prime factors of x(x + 1) for smooth twins under the pair model on a grid (no data).
- `stormer_tail_pell_predict.py`: Square part of x(x + 1) in the far tail of smooth twins under the pair model on a grid (no data).
- `stormer_yield_table.py`: Yield table for searchers of large smooth twins, read from the pair-model grid file (no new model run).
- `twin_smooth_crypto.py`: Twin-smooth factors at the parameters of isogeny-cryptography papers (extrapolation, no data).
- `twin_smooth_pair_grid.py`: The pair model for n, n + 1 computed on a grid, without the saddle-point approximation (no data).
- `twin_smooth_pair_predict.py`: Predictions for the pair-saddle blind test (MDs/30-insights/observations/twin-smooth-pair-saddle.md). No data.
- `twin_smooth_pair_saddle.py`: Two-dimensional saddle point for twin smooth numbers n, n + 1 (no data).

Docstrings and comments refer to internal working notes that are not published: `MDs/00-system/`, `MDs/30-insights/`, `MDs/40-agents/`, task ids such as T-015, T-019.
"The entry" is the working note a script was written for. Some docstrings describe the order of our
work ("blind test", commit ids). That is a record of how we worked, not evidence for the claims. The
evidence is on the card: agreement with data published by others, model constants that are derived
rather than fitted, and results that reproduce from these scripts.

`labcore.py --check` compares its fast kernels with reference functions from scripts that are not part of this card (lab_liouville_correlations.py, lab_liouville_windows2.py, lab_prime_predecessors.py). No command of this card calls it; the reruns in `../REPRODUCE.md` are the check for this card.
