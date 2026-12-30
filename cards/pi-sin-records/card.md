# Flint Hills partial sums from the continued fraction of π

*Produced with AI agents in a private research notebook; not peer reviewed. What this means and how we work: [working protocol](../../methods/working-protocol.md).*

- id: `pi-sin-records`
- version: 1.0 (2026-12-30)
- report an error: open an issue in this repository (https://github.com/Adriano7/math-findings/issues)
- kind: calibration (the method reproduces known results)
- MSC 2020: 11J82, 11J70, 11Y60
- how we work: [working protocol](../../methods/working-protocol.md)
- licence: code MIT (`LICENSE`); text, visualization and our data CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`); content made by others keeps its licence ([`NOTICE.md`](NOTICE.md))
- visualization: [pi-sin-records--en.html](pi-sin-records--en.html) (download and open locally; GitHub shows HTML as source)

## Claim

The Flint Hills series is S = Σ 1 / (n³ sin² n). A term is large when n lies very close to a multiple of π, and the continued fraction of π decides where that happens. Decade d is the range 10^(d−1) < n ≤ 10^d (decade 1 is 1 ≤ n ≤ 10), and a decade sum is the sum of the terms in it. A simple "near multiples" model, built only from the convergents of π, accounts for almost all of each decade sum, and for more of it the larger its candidate set:

- the records of min |sin n| for n ≤ 10¹⁰ are exactly 20 numbers: n = 1 and the 19 numerators of the convergents of π from 3 to 6 167 950 454;
- in the four decades (10⁶, 10¹⁰], all n outside the model's set B carry only 0.003-0.008% of each decade sum. These decades played no part in choosing set B, which was chosen on (10⁴, 10⁶], where the n outside it carry 0.05-0.09%. Below 10⁴ the comparison tests almost nothing: set B contains every n ≤ 8 796, so there the model is nearly the series itself;
- this remainder is not a background of other n. Doubling both limits of set B three times (sets C, D and E) cuts it in (10⁶, 10¹⁰] to 0.00007-0.00026%, by a factor of 2-4.5 per doubling, with no floor in sight;
- the full scan gives S(10¹⁰) = 30.314546122963165. The exact sum for n ≤ 10⁵ plus the decade sums above 10⁵, added without rounding, gives 30.31454612296317 (the scan is 4.2 · 10⁻¹⁵ low), the value of an independent computation;
- S(10¹⁰) plus the model for (10¹⁰, 10¹⁵] gives 30.3145461591433, which differs from OEIS A400905 (30.3145461591433092…) by −1.2 · 10⁻¹⁴. Of that, −0.4 · 10⁻¹⁴ is the rounding of the scan and −0.7 · 10⁻¹⁴ the terms above 10¹⁰ that the model leaves out: those outside set B up to 10¹⁵ (0.6 · 10⁻¹⁴ in set E), and all terms above 10¹⁵ (about 1.4 · 10⁻¹⁵ in set E);
- computed positive terms alone (the scan to 10¹⁰ with the rounding removed, set E to 10¹⁵, and the n = i·p_k + j·p_(k−1) of set E from 10¹⁵ to 10³⁰) add up to 30.3145461591433091, which is 1.4 · 10⁻¹⁶ below A400905. This is a lower bound for the series and agrees with A400905. It does not decide the 16th decimal: the terms we did not compute (above 10¹⁰ outside set E) have no upper bound.

This is a calibration card: the records, S(10¹⁰) and the value of A400905 to 15 decimals were known before. It shows that the scan and the model are reliable. Our own measurement is how much of each decade the candidate sets n = i·p_k + j·p_(k−1) cover as they grow, with the remainder measured. It keeps shrinking, so it measures where the set is cut off, not a background of other n. The files give model and scan totals per decade, not a table per (k, i, j).

## The model in one paragraph

|sin n| = sin(π ‖n/π‖), where ‖·‖ is the distance to the nearest integer. By Lagrange's theorem on best approximations, new minima of ‖n/π‖ occur exactly at n = 1 and at the numerators p_k of the convergents p_k / q_k of π (3/1, 22/7, 333/106, 355/113, …). The large terms of the series sit at small integer combinations n = i·p_k + j·p_(k−1): multiples of a good approximation (j = 0) and their neighbours (j ≠ 0; j = 1 with 0 < i < a_(k+1) gives the intermediate fractions, or semiconvergents). The model sums the exact terms over all such n in each decade. Set A takes 0 ≤ i < 30, |j| ≤ 30; set B takes 0 ≤ i < 60, |j| ≤ 60, plus 0 ≤ i < 400, |j| ≤ 20. Set B was chosen after looking at the decades (10⁴, 10⁶]: there long runs of multiples of 355 reach i ≈ 300, and set A explains only 23% of (10⁴, 10⁵]. With p_1 = 22 and p_0 = 3 the combinations cover every integer up to 8 796 in set B (up to 686 in set A). Sets C, D and E multiply both limits of set B by 2, 4 and 8 (E: 0 ≤ i < 480, |j| ≤ 480, plus 0 ≤ i < 3 200, |j| ≤ 160); D and E contain every n ≤ 10⁵. The model is a subset of the series, so a measured decade sum can only be larger, up to rounding.

What decides the sum: single large partial quotients of π and their multiples. 292 after 355/113 gives the term 24.6 at n = 355. 14 after 5 419 351 gives most of what the series collects between 10⁶ and 10¹⁰. 84 after 21 053 343 141 makes the decade (10¹⁰, 10¹¹] larger than the two decades before it together (about 3.5 times).

## Evidence

| check | data | status of the data | result |
|---|---|---|---|
| records of min \|sin n\|, n ≤ 10¹⁰ | OEIS A046947 | published sequence; the statement itself is Lagrange's theorem | the 20 records match exactly, with no other n |
| decade sums (10⁶, 10¹⁰] | full scan of all n ≤ 10¹⁰ | our scan, checked against mpmath: relative error ≤ 1.01 · 10⁻¹⁰ at all 20 records (`records`; 6 of them also in `checks`) and at 20 random n | scan / model B = 1.000027, 1.000029, 1.000077, 1.000049; with set E the excess falls to 2.6, 1.3, 1.0 and 0.7 · 10⁻⁶ ([`saturation.json`](MDs/40-agents/lab/pi-sin-records/saturation.json)) |
| S(25 000) | Haskell wiki, "Shootout/Partial sums" benchmark | published reference output | 30.314520404066 vs 30.314520404 ([`external_compare.json`](MDs/40-agents/lab/pi-sin-records/external_compare.json)) |
| S(10¹⁰) | bigcompute.science, "Flint Hills Series: Partial Sums to 10¹⁰ with Spike Decomposition" | independent computation (other code), not peer reviewed | 30.31454612296317 vs ours 30.314546122963165, or 30.3145461229631691 with the rounding removed (`external_compare.json`) |
| S(10¹⁰) + model tail to 10¹⁵ | OEIS A400905 | published constant, method not described, assumes convergence | difference −1.2 · 10⁻¹⁴ (`external_compare.json`); computed terms to 10³⁰ reach A400905 − 1.4 · 10⁻¹⁶ ([`lower_bound.json`](MDs/40-agents/lab/pi-sin-records/lower_bound.json)) |

## Open predictions

The model gives decade sums beyond the scan: 3.6155 · 10⁻⁸ for (10¹⁰, 10¹¹], almost all from the single term at n = 21 053 343 141, then 2.08 · 10⁻¹¹, 3.76 · 10⁻¹², 1.2 · 10⁻¹³ and 6 · 10⁻¹⁴ for the next four decades up to 10¹⁵. File: [tail.json](MDs/40-agents/lab/pi-sin-records/tail.json). Set E changes these by at most 3 · 10⁻⁴ relative (`saturation.json`). A scan of (10¹⁰, 10¹¹] would check the first value. The prediction is weak: almost all of the first value is one term, computed exactly.

## Caveats

- **A finite scan says nothing about convergence.** Whether the series converges depends on the irrationality measure μ(π). Alekseyev (2011) showed that convergence forces μ(π) ≤ 5/2, and Meiburg (2022) that μ(π) < 5/2 is enough for convergence. No refereed work shows μ(π) < 5/2: the best bound in a refereed journal is μ(π) ≤ 7.1032 (Zeilberger and Zudilin, 2020); 2026 preprints claim 7.1019 (Bai, arXiv:2609.11276) and 6.0446 (Moor and Rieck, arXiv:2611.37544, formalized in Lean). A preprint by OpenAI in the openai/math repository ("The irrationality exponent of π is 2", 2026-09-24, result 017) claims μ(π) = 2 and, as a corollary, that the series converges. Its Lean development is reported by OpenAI to prove μ(π) = 2; MathVet, an independent audit of the openai/math Lean statements, checked that the main formal statement matches the paper's theorem. The development also contains a summability theorem for the series, but OpenAI's own Lean notes (`lean/docs/017.md`) and MathVet both list convergence as outside the checked statement. The preprint has not been peer reviewed, and we did not compile or check the formalization. If it holds, the series converges and this caveat is settled.
- **The lower bound agrees with A400905 but does not test its last digits.** The OEIS entry gives 30 digits and does not describe its method. Our lower bound needs no convergence: it is a sum of finitely many terms of the series. Its parts are the exact sum for n ≤ 10⁵ (mpmath, 40 digits), the decade sums of the scan for (10⁵, 10¹⁰], added in mpmath (re-summed term by term with `math.fsum`, they agree to 3.3 · 10⁻¹⁸), and terms above 10¹⁰ from integer arithmetic with π to 45 digits or mpmath at 80 digits. The bound sits 1.4 · 10⁻¹⁶ below A400905 only because the rounding of the scan is removed (4.2 · 10⁻¹⁵); the scan's own partial sums are each one double (a step of 3.6 · 10⁻¹⁵ near 30.3) and are not used for it. The bound agrees with A400905 to 15 decimals; S(10¹⁰) plus set E differs from it at the 15th decimal, S(10¹⁰) plus model B at the 13th.
- **The independent S(10¹⁰) comes from an unreviewed web page.** It is signed with the handle "cahlen", and its footer names Cahlen Humphreys (seen 2026-10-22); the bibliography of López Zapata (2026) attributes it to C. Humphreys as well. We count it as independent because it uses different code: a CUDA kernel with Kahan summation, and the 19 convergent terms in quad-double arithmetic. Its checkpoints for N = 10⁶ … 10⁹ are not partial sums: each adds all 19 convergent terms up to 10¹⁰. After removing the terms above N, the checkpoints for 10⁸ and 10⁹ agree with our scan to 6.3 · 10⁻¹⁵ (the page prints 14 decimals). Those for 10⁶ and 10⁷ still differ by 4.3 · 10⁻⁷ and 1.7 · 10⁻⁷, because the page prints the same value for 10⁶, 10⁷ and 10⁸ (30.31454612095634): the rows for 10⁶ and 10⁷ repeat the row for 10⁸, so only 10⁸, 10⁹ and 10¹⁰ are real checkpoints. The values, the code commit and the comparison are in `external_compare.json`.
- **Summation in double precision loses small terms.** The first version of our scan summed into one running double and lost about 1.2 · 10⁻¹⁰ by 10¹⁰. The scan now sums blocks separately and combines decade sums with exact summation (`math.fsum`). What remains is the rounding of the first decades and of the partial sums: the scan's S(10⁵) is 4.7 · 10⁻¹⁵ below the exact sum (mpmath, 40 digits), and its S(10¹⁰) 4.2 · 10⁻¹⁵ below the exact sum to 10⁵ plus the decade sums above it.
- **Decade 1 differs between the two files.** [`pi_data.json`](MDs/40-agents/lab/pi-sin-records/pi_data.json) counts it as 1 ≤ n ≤ 10 and includes the term 1/sin² 1 ≈ 1.412 at n = 1. [`pi_pred.json`](MDs/40-agents/lab/pi-sin-records/pi_pred.json) keeps n = 1 out of all decades, so its decade 1 is 2.126 against the scan's 3.539. `pi_pred.json` was computed with nmax = 10¹², which the file does not record.

## Literature

Search on 2026-10-12 in EN, FR, DE, RU, PL, ZH and JA: arXiv API, zbMATH Open, OEIS (with the edit history of A400905), MathOverflow and Math StackExchange, web search. The records at the convergents are standard (A046947). That the sum is carried by the convergents and their multiples is known: D. Simmons on MathOverflow (2014, S ≤ C + ζ(5) · Σ over convergents), Dan (2026, multiples with the factor ζ(5)), López Zapata (2026, blocks between convergents). S(10¹⁰) was computed before us (bigcompute.science, 2026-03-29). Not found: a numerical split of decade sums into i·p_k + j·p_(k−1) with j ≠ 0 and the remainder measured. A narrow search on 2026-10-22 (same languages; OEIS history of A400905, arXiv, zbMATH, MathOverflow, Math StackExchange, GitHub, web) found no value of the whole sum with more than 14 decimals other than A400905, and no report on its accuracy; the SeqFan mailing list archive could not be opened. The status of μ(π) and of result 017 was refreshed on 2026-12-22 (arXiv, zbMATH, OEIS, MathOverflow, GitHub; same languages): two new preprint bounds and the MathVet audit, no new value of the sum. All results were produced with AI help, and the language model may have known literature from training.

## Sources

- M. A. Alekseyev, "On convergence of the Flint Hills series", arXiv:1104.5100 (2011).
- A. Meiburg, "Bounds on Irrationality Measures and the Flint-Hills Series", arXiv:2208.13356 (2022).
- Y. Dan, "Critical convergence and Hausdorff measures for generalized Flint Hills series", arXiv:2609.12338 (2026).
- C. H. López Zapata, "A Continued-Fraction Criterion for the Flint Hills Series, and the Integer Sequences It Generates", arXiv:2603.09719 v5 (2026).
- C. Humphreys, "Flint Hills Series: Partial Sums to 10¹⁰ with Spike Decomposition", bigcompute.science, 2026-03-29, https://bigcompute.science/experiments/flint-hills-series/, code https://github.com/cahlen/idontknow (commit 52a9539, directory `scripts/experiments/flint-hills`).
- D. Zeilberger, W. Zudilin, "The irrationality measure of π is at most 7.103205334137…", Moscow J. Combinatorics and Number Theory 9 (2020), arXiv:1912.06345.
- OpenAI, "The irrationality exponent of π is 2", preprint, 2026-09-24, result 017 of the openai/math repository, https://github.com/openai/math, read at commit fd4aeeb2e (directory `preprints/The-irrationality-exponent-of-pi-is-2-September-24-2026`, Lean description `lean/docs/017.md`).
- MathOverflow question 24579, answers by W. Zudilin (2010) and D. Simmons (2014), https://mathoverflow.net/questions/24579.
- Y. Bai, "The irrationality measure of π is at most 7.101862832357", arXiv:2609.11276v2 (2026-09-11), preprint, read 2026-12-22.
- M. Moor, B. Rieck, "A family of integrals for π with the symmetry z ↦ 2/z, and the bound μ(π) ≤ 6.0446", arXiv:2611.37544v1 (2026-11-27), preprint, read 2026-12-22.
- MathVet, fidelity table for the openai/math Lean statements, https://github.com/mathvet/mathvet/blob/main/reviews/openai-math/fidelity-table.json (row 017), branch `main` read 2026-12-22; the openai/math text and Lean files of result 017 were unchanged between commit fd4aeeb2e and 2026-12-20.
- OEIS A046947, A002485, A400905, https://oeis.org/A400905.
- Haskell wiki, "Shootout/Partial sums", reference output for N = 25 000, https://wiki.haskell.org/Shootout/Partial_sums.

## Reproduction

Commands, run times and how to compare a rerun with the published files: [REPRODUCE.md](REPRODUCE.md). The full scan to 10¹⁰ takes about 30 s on 12 threads.

## How to cite

Adrian Gadzina, *Flint Hills partial sums from the continued fraction of π*, math-findings card `pi-sin-records`, version 1.0, 2026-12-30, https://github.com/Adriano7/math-findings. The DOI of the repository is in `CITATION.cff` at its root.
