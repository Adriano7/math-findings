# The pair model for smooth twins

Used by: `stormer-counts`. The same model with other local factors stands behind three cards that are not yet published (smooth twins in cryptography, smooth pairs n, n + h, and a kink of the pair density at u = 2).

Scripts named on this page are in the `scripts/` folder of each card that uses them, for example `../cards/stormer-counts/scripts/`. Numbers marked "(self-check)" come from checks inside the scripts whose output is not archived as a file.

A number is B-smooth when all its prime factors are at most B. A B-smooth twin is a pair x, x + 1 of B-smooth numbers. Størmer proved that for each B there are only finitely many. N(B) is their number and L(B) the largest x.

The model is heuristic. Nothing in it is proved, and it has no parameters fitted to data.

## 1. What the model counts

Write a B-smooth number as an exponent vector v = (v_p) over the primes p ≤ B, so n = Π p^(v_p) and ln n = Σ v_p ln p. A smooth twin is a pair of vectors (v, w) with no common prime and e^(S(w)) − e^(S(v)) = 1, where S(v) = Σ v_p ln p.

The heuristic: take two smooth numbers n, m of size about x. Without extra information, the chance that m − n = 1 is about 1/x. Knowing how each prime p divides n and m changes that chance by a local factor:

| p divides | local factor | reason |
|---|---|---|
| neither n nor m | λ₀(p) = p(p − 2) / (p − 1)² | n, m are units mod p and m − n ≡ 1 for p − 2 of the (p − 1)² unit pairs |
| exactly one of them | λ₁(p) = p / (p − 1) | the other one must be ≡ ±1 mod p, chance 1 / (p − 1) |
| both | 0 | n and n + 1 are coprime |

λ₀(2) = 0, so one number of the pair is always even. Every prime p > B divides neither number, so it contributes λ₀(p). The product over p > B converges, and the scripts sum it up to 10⁷ (the rest is below 10⁻⁷ in the log).

The model rests on three assumptions:

- the local factors are independent across primes, the same independence of exponents that gives the density of a single smooth number, applied to a pair;
- apart from the local factors, the difference of two numbers near x is uniform, so the chance that it equals 1 is 1/x;
- for the tail and the largest twins (section 5), twins above 10¹⁰ form a Poisson process.

The weighted count of pairs has the Dirichlet-type transform

Z(s₁, s₂) = Π_{p ≤ B} [λ₀ + λ₁ (A_p(s₁) + A_p(s₂))] · Π_{p > B} λ₀,  A_p(s) = p^(−s) / (1 − p^(−s)).

For pairs n, n + h with h > 1, primes q dividing h get a different factor F_q (both numbers may share q up to its power in h). For p ± 1 around a prime p there is one more factor for the primality of 2m + 1. The scripts that use these variants are listed in the cards that need them.

## 2. Two ways to evaluate it

**Saddle point (S_pair).** Invert Z with a two-dimensional Gaussian saddle point and divide by the square of the one-dimensional saddle point for a single smooth number. The result S_pair is the ratio "pair density / independent density". The pair has to share the small primes, so each number sits at a shifted saddle point β < α (α is the usual Hildebrand-Tenenbaum saddle point of one smooth number). The shift lowers the exponential factor: the saddle point minimizes e^(2st) · Z(s, s), so moving from the old point to it can only make that factor smaller. Together with the new Gaussian determinant, S_pair came out below S_HT in every cell we computed.

Evaluating Z at the old point α, without the shift and without the new Gaussian determinant, gives exactly an earlier unshifted estimate S_HT (checked to 10⁻¹³, self-check). Script: `scripts/twin_smooth_pair_saddle.py`.

**Grid (main method).** Count weighted exponent vectors directly on a grid in t = ln n with step δ. No Gaussian approximation is used:

- start with G[0, 0] = 1 and add primes in increasing order;
- for each prime p, combine the current array with p^k on one side (factor λ₁) or on neither side (factor λ₀), with the shift k ln p rounded to the grid separately for every power;
- each vector carries the exact weight n^(−1/2), so a pair carries (nm)^(−1/2) ≈ 1/x on the diagonal;
- the expected number of twins with ln x in diagonal cell i is G[i, i] / δ · Π_{p > B} λ₀(p).

One pass over the primes gives the counts for every B = p_k on the way, so increments N(p_k) − N(p_(k−1)) are differences of two reads of the same pass. Scripts: `scripts/twin_smooth_pair_grid.py` (fixed y, relative y = x^t, cells, counts) and the Størmer scripts listed in section 9, which import its kernels.

**How far apart they are.** On 32 cells at 10⁸-10¹⁰ (y = 80-30 000), S_pair is off by 0.03-0.4% in S. In counts of B-smooth twins for fixed B = 150-200 it is off by 2-6% per decade between 10⁶ and 10¹⁰ (self-check). For B = 211-541 the two methods differ by 1.9-2.9% in total N(B). Wherever data exist, the grid is closer to them. S_pair is kept as a closed formula. All reference numbers on the card come from the grid.

## 2a. Every constant in the model

No number in the model is estimated from smooth-twin data. The table lists every constant and where it comes from.

| constant | value | where it comes from |
|---|---|---|
| local factor, p divides neither number | p(p − 2) / (p − 1)² | counting unit pairs mod p (section 1) |
| local factor, p divides exactly one | p / (p − 1) | same |
| local factor, p divides both | 0 | n and n + 1 are coprime |
| chance that two numbers near x differ by 1 | 1/x, as the weight n^(−1/2) per number | uniform differences, no correction |
| independence across primes | assumption | the same assumption as in the density of one smooth number |
| product over p > B | summed up to 10⁷ | truncation, the rest is below 10⁻⁷ in the log |
| exact part | x < 10¹⁰ | sieve count, not a model value; above it only the model is used |
| grid step δ | 0.005 and 0.01 | numerical, both are reported and the spread is the uncertainty (section 3) |
| upper end of the grid | 2¹⁹⁰ | truncation, the mass above 2¹⁸⁰ is at most 0.0016 twins |

How to check this: `stormer_counts_grid_predict.py` reads three files. `stormer_pred.sieve.json` holds the exact counts for x < 10¹⁰ from our own sieve. `stormer_pred.json` (the saddle-point version) is used only for a comparison column. `inc_pred_<δ>.json` is used only for a control of k = 25-46. No file with published twin data is read when these predictions are computed; the published data enter in separate comparison scripts (`lab_*.py`). Two other prediction scripts do read published twins, for a side purpose: `stormer_largest_known_predict.py` calibrates its alternative hypothesis on the 199-smooth list, and `stormer_records_predict.py` uses the OEIS A002072 records as a control.

## 3. Numerical accuracy of the grid

- **Grid step.** Rounding moves each number by a few cells, so counts in one decade change by about 0.3-0.5% between δ = 0.02 and 0.0025 (self-check). The same shift sits in the single-number and pair arrays, so S changes much less: between δ = 0.01 and 0.02 under 0.05% for y ≥ 3000, 0.07% at y = 300 and 0.2% at y = 80. For N(B), δ = 0.005 and 0.01 differ by at most 0.013% for k ≤ 70 and 0.006% for k = 100. Every result file is computed at two grid steps, and the spread is reported as the computational uncertainty.
- **Upper limit.** The grid stops at 2¹⁹⁰ for k ≤ 100. The mass above 2¹⁸⁰ is at most 0.0016 twins (k = 100).
- **Window averaging (cells mode only).** When S is averaged as G / g² over ±w cells at one threshold y, the mean is biased near u = ln x / ln y = 2, up to about 0.0004 at δ = 0.01, w = 10. The option `--local-y` reads every cell at its own y = n^t and removes this bias. Counts for fixed B are plain integrals over ln x and do not have this problem.
- **Averaging bug in older scripts.** Scripts that smoothed the grid as mean(G) / mean(g)² overestimate S by about 0.2-0.3%. They are frozen, not shipped with the cards, and print a `KNOWN_ISSUE` warning at start: `twin_smooth_pair_dp.py`, `twin_smooth_pair_dp_large_y.py`, `twin_smooth_pair_dp_predict.py`. They are used only to reproduce old files, never for new numbers.

## 4. Counting N(B)

N(B) = exact count of twins with x < 10¹⁰ + Λ_B(10¹⁰),

where Λ_B(X) is the model count of twins above X (the sum of diagonal cells from X up). The exact part comes from a sieve over x < 10¹⁰ (`scripts/stormer_predict.py`, file `stormer_pred.sieve.json`). The exact share is 91% at B = 97, 44% at B = 199 (155 021 of 348 865 twins) and 3% at B = 541, so a relative model error on the part x ≥ 10¹⁰ is larger than on the total: 1.8 times at B = 199, about 3 times at B = 151, about 11 times at B = 97.

The boundary cell at 10¹⁰ is split: only the part above 10¹⁰ is taken. An older script (`stormer_increments_predict.py`) took whole cells from round(ln 10¹⁰ / δ), which changes the part above 10¹⁰ by 0.03-0.1% and N by 0.009-0.02% for k = 25-46 (about one cell). The card uses the split reading (`stormer_counts_grid_predict.py`).

**Growth with B.** At s₁ = s₂ = ½ the transform is ln Z(½, ½) = Σ_{p ≤ B} ln[λ₀ + 2λ₁ p^(−1/2) / (1 − p^(−1/2))] + Σ_{p > B} ln λ₀ ≈ Σ_{p ≤ B} 2 / (√p − 1) ≈ 4√B / ln B, and with s = π(B) ≈ B / ln B this is 4√(s / ln s). The twin count is dominated by sizes where the pair saddle point equals ½; keeping only the diagonal m − n = 1 costs a lower-order term, so ln N(B) ≈ (4 + o(1)) · √(s / ln s). The convergence is slow: ln Z(½, ½) / √(s / ln s) is 4.6-4.8 for s = 25-100, while ln N(B) / √(s / ln s) is 3.41, 3.68 and 3.92 at s = 25, 46 and 100.

## 5. Tail and largest twins

Twins above 10¹⁰ are modelled as a Poisson process with intensity from the grid. Then:

- the level X_m with Λ_B(X_m) = m is where the model expects m twins above;
- the j-th largest twin x₍ⱼ₎ satisfies Λ_B(x₍ⱼ₎) ~ Gamma(j, 1), so P(L(B) < X) = exp(−Λ_B(X)) and quantiles of L(B) follow;
- for several B at once the counts share points (a twin for p_(k−1) is a twin for p_k). The null model is nested: the increment for each k is an independent Poisson process with intensity Λ_k − Λ_(k−1), and N_k is the sum of increments up to k. Null distributions of test statistics are simulated from this (200 000 runs for the tail test);
- for the largest new twin L_k at each k (largest prime factor of x(x + 1) exactly p_k), U_k = exp(−[Λ_k(L_k) − Λ_(k−1)(L_k)]) is uniform on (0, 1) under the model. A tail F times heavier gives mean F / (F + 1). This is the statistic for the largest known twins, B = 211-541.

## 6. Tilted grid for conditional means

To predict the mean of a quantity w over twins of a given size (for example the number of prime factors q ≥ B/10 in x(x + 1), or ln D for the squarefree part D), the pass runs with weight e^(s·w) per vector. Three arrays G, ∂G/∂s and ∂²G/∂s² at s = 0 give E[w | t] and Var[w | t] on the diagonal. Scripts: `stormer_tail_pell_predict.py` (ln D), `stormer_tail_large_factors_predict.py` (large factors). The derivatives are checked against finite differences of the tilted grid (relative error 10⁻⁶ to 10⁻⁷, self-check).

## 7. Checks against published values

| quantity | published value | model (grid unless noted) | status of the published value |
|---|---|---|---|
| N(7) = 23 | Størmer, classical | sieve gives 23 | proved |
| N(B), B = 101-151 (k = 26-36) | OEIS A002071, comments (the same counts as the list below) | list / grid 1.0035-1.0074; S_pair 0.994-1.002 | computed unconditionally by Lehmer's method (OEIS comments, 2026; k = 24-36 from one unrefereed preprint; earlier conditional on an effective abc conjecture) |
| N(B), B = 97-199 (k = 25-46) | complete 199-smooth list, Zenodo 10.5281/zenodo.18234089 | list / grid 1.001-1.007 on N(B); 1.002-1.045 on the part above 10¹⁰ (model 0.2-4.5% low, all lists) | complete under Conjecture 7.1 of arXiv 2509.17699 |
| N(199) = 348 865 | same list | 348 401-348 442 (δ = 0.01 / 0.005) | same |
| N(B), B = 250, 300, 350, 400 | Table 2 of arXiv 2509.17699 v3 (file `table2_lower_bounds.json`) | found / grid 1.0003-1.0015 | lower bounds (twins found so far) |
| largest known twins, B = 211-541 | `newtwins_largest_collect.txt` in the same Zenodo record | mean U_k 0.511, model 0.5 (95%: 0.423-0.577) | largest known, not largest existing |

Checks of the scripts themselves (not published values, self-checks): the sieve matches direct factoring for k = 4, 10, 25 and x < 2 · 10⁵; the grid reproduces direct counts of S on 32 cells at 10⁸-10¹⁰ to 0.0001-0.0004 for y = 3000 and 30 000; the large-factor tilt matches a direct count for B = 31 (6.865 vs 6.879).

## 8. Known limits

- **Far tail of one list.** Pooled over the nested lists for B = 97-199 of the complete 199-smooth list, the few dozen largest twins lie about 1.2-1.6 times above the model; single lists vary (e.g. 0.8 at B = 97 for the levels of 30 and 10 twins, 0.67 at B = 151 for 3 twins). The pooled ratio is 1.28, above the pre-set threshold 1.228, so the recorded verdict is H1, "the model underestimates the far tail" (`tail_data.json`); p ≈ 0.002 in the nested null. No mechanism was found: derived pairs x = T_n(y), the square part of x(x + 1) in the far tail relative to the band below it, clustering and large prime factors all match the model. The sign is the same as the shortfall of the model on the whole part above 10¹⁰ (section 7), so the two may be one effect growing toward the tail. The largest known twins for B = 211-541 (mean U 0.511) rule out an excess of F = 1.6 but not of F ≈ 1.3: that would give an expected mean of 0.565, inside the null range 0.423-0.577, with power 0.25. The discrepancy is open; complete lists for B > 199 would decide it.
- **Kink at u = 2.** The pair density S(u) of the model has a jump in its first derivative at u = 2, which single-number densities do not have. It is a property of the model and of real pairs, not a grid error (a separate card, not yet published).
- **Small mismatch in the square part.** Below the far tail the model gives a slightly too large squarefree part D of x(x + 1): by 0.010 in ln D / ln(2x + 1) between levels X_1000 and X_300 (p ≈ 0.001, `cal_data.json`) and by 0.022 between X_300 and X_30 (null range ±0.011, `pell_data.json`). This is unresolved and has no visible effect on counts.

## 9. Scripts and run times

Full-run times on a 6-core / 12-thread machine. "Full" is all 12 threads, "eco" is 10 threads at low priority (`taskset -c 1-5,7-11 nice -n 19`).

| script | produces | time |
|---|---|---|
| `stormer_predict.py` | sieve counts x < 10¹⁰ and S_pair predictions, k = 25-100 | 657 s |
| `stormer_counts_grid_predict.py` | grid N(B), tail levels, L(B) quantiles, k = 25-100 | 204 s / 802 s (δ = 0.01 / 0.005, full) |
| `stormer_increments_predict.py` | increments by size, k = 24-46 | 14 / 28 / 81 s (δ = 0.02 / 0.01 / 0.005) |
| `stormer_tail_grid_predict.py` | tail levels, order statistics, nested null | 59 s / 138 s (δ = 0.01 / 0.005) |
| `stormer_largest_known_predict.py` | U_k null and power | 56 s |
| `stormer_tail_large_factors_predict.py` | large-factor tilt | 315 s (δ = 0.02, full) / 1411 s (δ = 0.01, eco, clean run; the shipped file records 1709 s from a run that shared the machine), 4 GB RAM |
| `stormer_tail_pell_predict.py` | ln D tilt | about 150 s / 60 s (δ = 0.01 / 0.02; the calibration band about 185 s / 90 s) |
| `twin_smooth_pair_grid.py fixed` | S on 32 cells at 10⁸-10¹⁰ | 63 s / 257 s (δ = 0.02 / 0.01) |
| `twin_smooth_pair_predict.py` | S_pair and S_HT on the same cells | 44 s |
