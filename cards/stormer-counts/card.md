# How many smooth twins are there? A model for Størmer's problem

*Produced with AI agents in a private research notebook; not peer reviewed. What this means and how we work: [working protocol](../../methods/working-protocol.md).*

- id: `stormer-counts`
- version: 1.0 (2026-12-30)
- report an error: open an issue in this repository (https://github.com/Adriano7/math-findings/issues)
- kind: finding
- MSC 2020: 11N25, 11D61, 11Y55
- method: [the pair model for smooth twins](../../methods/twin-smooth-pair-model.md)
- how we work: [working protocol](../../methods/working-protocol.md)
- licence: code MIT (`LICENSE`); text, visualization and our data CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`); content made by others keeps its licence ([`NOTICE.md`](NOTICE.md))
- visualization: [stormer-counts--en.html](stormer-counts--en.html) (download and open locally; GitHub shows HTML as source)

## Claim

A heuristic model with no fitted parameters predicts N(B), the number of pairs x, x + 1 that are both B-smooth (Størmer's problem). B = p_k is the k-th prime. N(B) is computed in two parts: an exact sieve count of the twins with x < 10¹⁰, plus the model for x ≥ 10¹⁰. The exact part is 91% of N(B) at B = 97, 67% at B = 151, 44% at B = 199, 42% at B = 211 and 3% at B = 541 (for B > 199: `exact_below_1e10` / `N_grid` in [`counts_pred_0.005.json.gz`](MDs/40-agents/lab/stormer-counts-grid-predictions/counts_pred_0.005.json.gz)), so the model's own accuracy is the one on the part above 10¹⁰:

- on the lists for B = 97-199 (complete under Conjecture 7.1 of arXiv 2509.17699), the model is low on every list. On the part above 10¹⁰, list / model is 1.015 at B = 97, rises to 1.045 at B = 103-109, falls to 1.015 at B = 139, rises a little to 1.019 at B = 157 and then falls to 1.002 at B = 199 (1.002-1.019 for B = 157-199). On the total N(B) this is 1.001-1.007 ([`split_check.json`](MDs/40-agents/lab/stormer-counts-grid-predictions/split_check.json));
- for B = 250-400 the model lies 0.03-0.15% below the published lower bounds (twins found so far), on the same side as on the complete lists.

The same model gives the size distribution of the twins that each new prime adds (60 of 63 size cells within 2 Poisson standard deviations), and values of N(B) for B = 211-541 that nobody has computed yet. It fails in the far tail: pooled over the complete lists for B = 97-199, which are nested and share twins, the few dozen largest twins lie 1.2-1.6 times above it, and we found no reason why (Caveats). Single lists vary: at B = 97 the count above the levels where the model expects 30 and 10 twins is 0.8 times the model. This is the card's one open discrepancy in the counts. A second one, a slightly smaller squarefree part (that is, a larger square part) of x(x + 1) below the far tail, has no visible effect on counts (Caveats).

The literature has bounds for N(B) and heuristics for the growth exponent and for the largest twin. We found no formula or heuristic that gives concrete values of N(B).

## The model in one paragraph

Two smooth numbers of size x differ by exactly 1 with chance about 1/x. Each prime p changes that chance by a local factor. The factor depends on whether p divides neither number (p(p − 2)/(p − 1)²), exactly one of them (p/(p − 1)) or both (0). The pair has to share the small primes, so each number in a twin is built differently from a typical smooth number of the same size. The model counts all exponent vectors with these weights on a grid in ln x, without a saddle-point approximation. Details, accuracy and scripts: [methods page](../../methods/twin-smooth-pair-model.md).

## Evidence

| check | data | status of the data | result |
|---|---|---|---|
| N(B), B = 97-199 | complete 199-smooth list (Zenodo); for B ≤ 151 the same counts are in OEIS A002071 | complete under Conjecture 7.1 of arXiv 2509.17699; OEIS terms for n = 22-36 computed unconditionally by Lehmer's method (OEIS comments, 2026); n = 24-36 from one unrefereed preprint | list / grid on the part above 10¹⁰: 1.002-1.045, all above 1, highest at B = 103-109; on the total N(B): 1.001-1.007. The saddle-point evaluation S_pair gives 0.983-1.002 (highest 1.0016 at B = 109, then falling with B) |
| N(B), B = 250-400 | Table 2 of arXiv 2509.17699 v3 (`table2_lower_bounds.json`) | lower bounds (twins found so far) | found / grid 1.0003-1.0015 |
| increments N(p_k) − N(p_(k−1)) by size, B = 101-199 | 199-smooth list | as above | 60 of 63 size cells (bins of log₂ x: 33.2-40, 40-50, 50-60) within 2 Poisson standard deviations, mean z² = 1.04; mean size of new twins within 0.2 bit for all 21 primes |
| largest known twin, B = 211-541 | `newtwins_largest_collect.txt` (Zenodo) | largest known, not largest existing | U = model probability that the largest new twin at this B lies at least this high (uniform on (0, 1) if the model is right, mean above 0.5 if real twins are larger): mean U = 0.511, model 0.5 (95% range 0.423-0.577) |
| structure of the largest twins | 199-smooth list | as above | number of prime factors ≥ B/10 in x(x + 1), counted with multiplicity, for the twins above the level X_30 where the model expects 30 twins (n = 267): data − model = 0.004 ± 0.115; no clustering; no excess of squares in the far tail relative to the band just below it (but see Caveats) |

Every row compares the same model (evaluated on the grid, a step δ in ln x, unless S_pair is named), with no constant estimated from twin data (see [constants of the model](../../methods/twin-smooth-pair-model.md#2a-every-constant-in-the-model)), against data computed by others.

Side result, from the model only: ln N(B) ≈ (4 + o(1)) · √(s / ln s), s = π(B). The constant 4 is derived from the model (its count is dominated by twins where the pair saddle point equals ½; methods page, section 4), not fitted. The convergence is slow: c(s) = ln N(B) / √(s / ln s) is 3.41 at s = 25, 3.68 at s = 46 and 3.92 at s = 100 in the model, and the lists give the same 3.41 and 3.68 (`split_check.json`).

## Open predictions

The reference file is [`counts_pred_0.005.json.gz`](MDs/40-agents/lab/stormer-counts-grid-predictions/counts_pred_0.005.json.gz) (grid δ = 0.005; δ = 0.01 is in [`counts_pred_0.01.json.gz`](MDs/40-agents/lab/stormer-counts-grid-predictions/counts_pred_0.01.json.gz)). It has N(B), tail levels X_m (the size above which the model expects m twins) and quantiles of log₂ L(B), where L(B) is the largest twin, for k = 25-100 (B = 97-541). Complete counts for k = 47-100 have not been published. Example: N(211) = 396 732, N(293) = 2 350 336, N(397) = 11 977 226, N(541) = 84 419 146. On the lists for B = 157-199 the model was 0.2-1.9% low on the part above 10¹⁰, and the gap fell with B. If that holds above B = 199, the true N(B) lies about 0-2% above these values; the lower bounds for B = 250-400 agree with this.

An older file, [`stormer_pred.json`](MDs/40-agents/lab/stormer-counts/stormer_pred.json), has the saddle-point evaluation (S_pair). Its N(B) are 1.9-2.9% higher for B = 211-541. The lower bounds for B = 250-400 lie 2.1-2.7% below it, so S_pair would be right only if the published searches had missed 2-3% of the twins; the grid already lies below the bounds. The file is kept for reproducibility only. Use the grid file.

Keys of each row in `rows` of the prediction files:

| key | meaning |
|---|---|
| `k`, `B` | B = p_k |
| `exact_below_1e10` | sieve count of twins with x < 10¹⁰ |
| `above_1e10` | model count of twins with x ≥ 10¹⁰ |
| `N_grid` | reference N(B) = the two above |
| `N_grid_whole_cells` | the same, with the boundary cell at 10¹⁰ taken whole (older reading, for a control) |
| `control_inc_pred_N_grid` | N_grid from the older increments script, for a control (null for k > 46) |
| `mass_above_top_minus_10_bits` | expected twins in the top 10 bits of the grid, a check that the grid reaches high enough |
| `N_pair_saddle`, `grid_over_pair`, `L_saddle_log2_q05_q50_q95` | the older S_pair evaluation, for comparison only |
| `levels_log2` | log₂ X_m for m = 1, 3, 10, 30, 100, 300, 1000 |
| `order_quantiles_log2` | for j = 1, 2, 3, 5, 10, 30: the 5%, 50% and 95% quantiles of log₂ of the j-th largest twin; j = 1 is L(B) |
| `lambda_fixed` | expected number of twins above 2^b, keyed by b |
| `grid` | pairs [log₂ X, expected number of twins above X], step 1/8 bit |

If the far-tail excess is real, it adds only a handful of twins per B (about 6-8 above X_30), far below 0.01% of N(B). It moves the median of L(B) up by about 0.8-0.9 bit at the pooled ratio of about 1.3, or 1.5-1.7 bits at 1.6, inside a 5-95% range of 12.7-14.6 bits for B = 211-541.

For searchers of large twins, [`yield_table.json`](MDs/40-agents/lab/stormer-counts-grid-predictions/yield_table.json) reads the grid file for every B = 97-541: N(B), the expected number of B-smooth twins above 2⁶⁴, 2¹²⁸ and 2¹⁵⁰, the quantiles of L(B), and for B = 211-541 the expected number of twins above the largest known B-smooth twin (the largest known twin whose largest prime is at most B, from the Zenodo list and the 199-smooth list) with the probability that at least one exists. Where the model expects 30 or fewer twins, the far tail of the 199-smooth list, pooled over B = 97-199, ran 1.2-1.6 times above it (Caveats), so those cells give the range from the model to 1.6 times the model. A selection:

| B | N(B) | above 2⁶⁴ | above 2¹²⁸ | above 2¹⁵⁰ | log₂ L(B): median (5-95%) | largest known, log₂ | expected above it | P(at least one) |
|---|---|---|---|---|---|---|---|---|
| 97 | 13 356 | 0.12-0.19 | 2 · 10⁻¹⁴ | 1 · 10⁻¹⁹ | 59.2 (54.9-66.2) | list complete | - | - |
| 151 | 85 650 | 50 | 1 · 10⁻⁹ | 5 · 10⁻¹⁴ | 77.9 (73.4-85.4) | list complete | - | - |
| 199 | 348 442 | 1 929 | 2 · 10⁻⁶ | 3 · 10⁻¹⁰ | 93.0 (88.3-100.9) | list complete | - | - |
| 211 | 396 732 | 2 616 | 4 · 10⁻⁶ | 5 · 10⁻¹⁰ | 94.5 (89.8-102.4) | 94.2 | 0.76-1.2 | 0.53-0.70 |
| 251 | 940 527 | 17 532 | 2 · 10⁻⁴ | 6 · 10⁻⁸ | 104.3 (99.4-112.4) | 102.2 | 1.3-2.1 | 0.73-0.87 |
| 293 | 2 350 336 | 107 056 | 0.011-0.018 | 5 · 10⁻⁶ | 114.9 (110.0-123.3) | 116.2 | 0.47-0.76 | 0.38-0.53 |
| 331 | 4 010 262 | 283 376 | 0.09-0.14 | 6 · 10⁻⁵ | 121.3 (116.3-129.8) | 128.3 | 0.083-0.13 | 0.08-0.12 |
| 397 | 11 977 226 | 1 771 561 | 4.5-7.2 | 7 · 10⁻³ | 134.6 (129.5-143.4) | 139.7 | 0.16-0.25 | 0.15-0.22 |
| 449 | 27 498 292 | 6 303 335 | 66 | 0.16-0.26 | 145.0 (139.7-154.0) | 144.1 | 0.89-1.4 | 0.59-0.76 |
| 499 | 55 465 036 | 17 179 484 | 543 | 2-3.3 | 153.9 (148.6-163.0) | 157.0 | 0.29-0.47 | 0.25-0.37 |
| 541 | 84 419 146 | 30 515 286 | 1 790 | 8.5-14 | 159.3 (153.9-168.5) | 157.0 | 1.3-2.1 | 0.73-0.88 |

These are twins that exist under the model, not twins a given search will find: the lattice and CHM searches behind the largest known twins are not exhaustive above their bounds. Per B the model gives a 7-85% chance (12-95% at 1.6 times) that a larger twin exists; the chances for neighbouring B are not independent, because a twin that is B-smooth is also smooth for every larger B. Below B = 199 the lists are complete, so the columns there are model statements only.

What would test the predictions: new twins above the largest known ones for B = 211-541 (how many, and at which B), complete lists of B-smooth twins for any B = 211-541, or new terms of OEIS A002071 for n ≥ 47.

## Caveats

- **Conditional data.** The 199-smooth list is complete under Conjecture 7.1 of arXiv 2509.17699, which is not proved. The OEIS values for n = 22-36 were long known only under an effective abc conjecture (c < rad(abc)²); in 2026 they were computed unconditionally by Lehmer's method, with the same values (comments in OEIS A002071: J. Voitle for n = 22-23, with an independent check, and M. M. Ross for n = 24-36; Ross's computation rests on one preprint that has not been refereed). The lower bounds for B = 250-400 and the largest known twins are unconditional, but they check the model from one side only.
- **Largest known is not largest existing.** For B > 400 the authors searched less. Missing large twins would lower U, so they would work against the model, not for it.
- **Open discrepancy in the far tail.** Pooled over the nested lists for B = 97-199 (they share twins, so the B are not independent replications), the few dozen largest twins lie about 1.2-1.6 times above the model: 1.21 / 1.38 / 1.64 times above the levels where the model expects 30 / 10 / 3 twins, pooled ratio 1.28 (single lists vary, e.g. 0.8 at B = 97 for 30 and 10 twins, 0.67 at B = 151 for 3 twins), p ≈ 0.002 under a Poisson model that lets the counts for different B share twins (methods page, section 5). The test's criterion for an excess, a pooled ratio of at least 1.228, is met: the verdict recorded in [`tail_data.json`](MDs/40-agents/lab/stormer-tail-grid/tail_data.json) is H1, "the model underestimates the far tail". It has the same sign as the shortfall above 10¹⁰ in the Claim: the model is low on every list by 0.2-4.5% on the whole part above 10¹⁰, and pooled over the lists by 20-60% for the largest twins, so it looks like one effect that grows toward the end of the distribution. No mechanism was found; derived pairs x = T_n(y), the square part of x(x + 1) in the far tail, clustering and large prime factors all match the model.
- **The largest known twins for B = 211-541 do not decide it.** Their mean U = 0.511 rules out an excess as strong as at the three largest twins of the list (a tail F = 1.6 times as dense as the model would give a mean of 0.616; a value as low as 0.511 has probability 0.17% then, self-check by simulation, not in a file). The pooled excess F ≈ 1.3 gives an expected mean of 0.565, inside the null range 0.423-0.577, and the test detects it with probability 0.25 ([`lk_pred.json`](MDs/40-agents/lab/stormer-largest-known/lk_pred.json)). Largest known twins can also miss pairs at the top, which would hide an excess. Complete lists for any B = 211-397 would decide.
- **Model, not proof.** The local factors are treated as independent. Nothing on this card is a theorem.
- **Square part below the far tail.** In the band between the levels X_300 and X_30 the twins have a smaller squarefree part D of x(x + 1) than the model predicts: d = −0.022 in ln D / ln(2x + 1), outside the null range ±0.011 ([`pell_data.json`](MDs/40-agents/lab/stormer-tail-pell/pell_data.json)); in the band X_1000-X_300 the shift is −0.010 (p ≈ 0.001, [`cal_data.json`](MDs/40-agents/lab/stormer-tail-pell-calibration/cal_data.json)). The far tail itself matches the model. No mechanism is known, and the effect on counts is not visible.
- **OEIS values.** The OEIS terms used in the checks are hard-coded in `lab_stormer_records.py` and `lab_stormer_increments.py`; their source is A002071 as retrieved on 2026-10-10. `A002071.json` and `A002072.json` (the JSON answers of the OEIS search) are listed for cross-checking only; no script reads them.

## Literature

Search on 2026-10-11 in 8 languages (EN, FR, NO, DE, RU, PL, ZH, JA): arXiv API, zbMATH Open, MathOverflow, OEIS, GitHub, Wikipedia, Wayback. Found: bounds (Størmer, Lehmer, Evertse, Erdős-Stewart-Tijdeman, Konyagin-Soundararajan, Harper, Ha-Soundararajan), the growth heuristic exp(s^(1/2 ± ε)) and heuristics for the largest twin (Erdős 1976, Mulder-Sterner-van Woerden). Not found: a formula or heuristic that gives concrete N(B), for example 348 865 for B = 200. A saddle-point shift that depends on side conditions is known in one dimension (de la Bretèche-Tenenbaum 2005, Tenenbaum-Wu). Its use for the pair n, n + 1 is new as far as we found. The search covered N(B) and the saddle-point model, not the increments or the largest twin. A refresh on 2026-12-22 (arXiv, OEIS, Zenodo, Crossref, zbMATH, IACR ePrint; same languages) found no model or new list for B > 199; it found the unconditional OEIS terms and the journal version of arXiv 2509.17699. All results were produced with AI help, and the language model may have known literature from training.

## Sources

- E. Mulder, B. Sterner, W. van Woerden, "Large smooth twins from short lattice vectors", arXiv:2509.17699, v3 2026-09-17; Res. Number Theory 12 (2026), article 115, DOI 10.1007/s40993-026-00821-3 (same Conjecture 7.1 and Table 2).
- E. Mulder, B. Sterner, W. van Woerden, "Smooth Twins", Zenodo, 2026-01-13, DOI 10.5281/zenodo.18234089, MIT license.
- OEIS A002071 and A002072, https://oeis.org/A002071, https://oeis.org/A002072.
- M. M. Ross, "Minimal Repair of Largest Prime Factors in Short Blocks: A Proof by Algorithm Through Diameter 162", preprint, Zenodo, 2026-12-04, DOI 10.5281/zenodo.24807959 (source of the unconditional OEIS A002071 terms for n = 24-36; not refereed, not read by us beyond the OEIS comment).
- F. Luca, F. Najman, "On the largest prime factor of x² − 1", Math. Comp. 80 (2011) 429-435, DOI 10.1090/S0025-5718-2010-02381-6; errata Math. Comp. 83 (2014) 337, DOI 10.1090/S0025-5718-2013-02696-8.

## Reproduction

Commands, run times and how to compare a rerun with the published files: [REPRODUCE.md](REPRODUCE.md). Files made by others and where to get them: [EXTERNAL.md](EXTERNAL.md). Script overview: methods page, section 9. The grid predictions: `.venv/bin/python scripts/stormer_counts_grid_predict.py OUT.json --delta 0.005 --kmin 25 --kmax 100 --top-bits 190` (802 s on 12 threads, 11 GB RAM).

## How to cite

Adrian Gadzina, *How many smooth twins are there? A model for Størmer's problem*, math-findings card `stormer-counts`, version 1.0, 2026-12-30, https://github.com/Adriano7/math-findings. The DOI of the repository is in `CITATION.cff` at its root.
