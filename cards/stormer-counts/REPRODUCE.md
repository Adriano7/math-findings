# Reproduce

Everything below runs from this card directory. Tested with Python 3.10.12 on a 6-core / 12-thread
desktop; the times in the table come from that machine, and the rows that name RAM need that much memory.

The data sit under `MDs/40-agents/lab/...` because the scripts are copied unchanged from the working
repository and read their inputs from that path, relative to their own folder.

1. Set up Python with the pinned versions (a newer numpy could change results):

   ```
   python3 -m venv .venv
   .venv/bin/pip install -r requirements-lab.txt
   ```

2. Download the external files listed in `EXTERNAL.md` and put them at the listed paths.

3. Check that the files are the published ones:

   ```
   python3 scripts/publish_verify.py
   ```

4. Rerun any result and compare it with the published file. Create the output folder first
   (`mkdir -p out`). Rows with an entry under "needs" read external files from step 2 and stop
   with FileNotFoundError without them.

   The comparison uses a canonical hash: sha256 of the decompressed content; for JSON the keys
   `seconds`, `seconds_grid`, `total_seconds`, `workers` are removed at every level and
   `json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)` is hashed as UTF-8.
   `scripts/publish_verify.py` implements exactly this, so a rerun that differs only in timing matches.

| published file | command | time | needs | compare |
|---|---|---|---|---|
| `MDs/40-agents/lab/stormer-counts/stormer_pred.json` | `.venv/bin/python scripts/stormer_predict.py out/stormer_pred.json` | 657 s (12 threads) | - | `python3 scripts/publish_verify.py out/stormer_pred.json MDs/40-agents/lab/stormer-counts/stormer_pred.json` |
| `MDs/40-agents/lab/stormer-counts-grid-predictions/counts_pred_0.005.json.gz` | `.venv/bin/python scripts/stormer_counts_grid_predict.py out/counts_pred_0.005.json --delta 0.005 --kmin 25 --kmax 100 --top-bits 190` | 802 s (12 threads), 11 GB RAM | - | `python3 scripts/publish_verify.py out/counts_pred_0.005.json MDs/40-agents/lab/stormer-counts-grid-predictions/counts_pred_0.005.json.gz` |
| `MDs/40-agents/lab/stormer-counts-grid-predictions/split_check.json` | `.venv/bin/python scripts/stormer_counts_split.py out/split_check.json` | 1 s | - | `python3 scripts/publish_verify.py out/split_check.json MDs/40-agents/lab/stormer-counts-grid-predictions/split_check.json` |
| `MDs/40-agents/lab/stormer-counts-grid-predictions/yield_table.json` | `.venv/bin/python scripts/stormer_yield_table.py out/yield_table.json` | 1 s | - | `python3 scripts/publish_verify.py out/yield_table.json MDs/40-agents/lab/stormer-counts-grid-predictions/yield_table.json` |
| `MDs/40-agents/lab/stormer-counts-grid-predictions/counts_pred_0.01.json.gz` | `.venv/bin/python scripts/stormer_counts_grid_predict.py out/counts_pred_0.01.json --delta 0.01 --kmin 25 --kmax 100 --top-bits 190` | 204 s (12 threads), 2.9 GB RAM | - | `python3 scripts/publish_verify.py out/counts_pred_0.01.json MDs/40-agents/lab/stormer-counts-grid-predictions/counts_pred_0.01.json.gz` |
| `MDs/40-agents/lab/stormer-increments/inc_pred_0.005.json` | `.venv/bin/python scripts/stormer_increments_predict.py out/inc_pred_0.005.json --delta 0.005` | 81 s | - | `python3 scripts/publish_verify.py out/inc_pred_0.005.json MDs/40-agents/lab/stormer-increments/inc_pred_0.005.json` |
| `MDs/40-agents/lab/stormer-increments/inc_pred_0.01.json` | `.venv/bin/python scripts/stormer_increments_predict.py out/inc_pred_0.01.json --delta 0.01` | 28 s | - | `python3 scripts/publish_verify.py out/inc_pred_0.01.json MDs/40-agents/lab/stormer-increments/inc_pred_0.01.json` |
| `MDs/40-agents/lab/stormer-increments/inc_pred_0.02.json` | `.venv/bin/python scripts/stormer_increments_predict.py out/inc_pred_0.02.json --delta 0.02` | 14 s | - | `python3 scripts/publish_verify.py out/inc_pred_0.02.json MDs/40-agents/lab/stormer-increments/inc_pred_0.02.json` |
| `MDs/40-agents/lab/stormer-increments/inc_data.json` | `.venv/bin/python scripts/lab_stormer_increments.py out/inc_data.json` | 4 s | `msvw-all200twins.txt.gz` | `python3 scripts/publish_verify.py out/inc_data.json MDs/40-agents/lab/stormer-increments/inc_data.json` |
| `MDs/40-agents/lab/stormer-records-order-statistics/chm150-full.json.gz` | `.venv/bin/python scripts/lab_twin_smooth_chm2.py --base 150 --workers 6 --out out/chm150-full.json.summary.json --full out/chm150-full.json` | 323 s | - | `python3 scripts/publish_verify.py out/chm150-full.json MDs/40-agents/lab/stormer-records-order-statistics/chm150-full.json.gz` |
| `MDs/40-agents/lab/stormer-records-order-statistics/records_pred.json` | `.venv/bin/python scripts/stormer_records_predict.py out/records_pred.json` | 274 s | `b002072.txt` | `python3 scripts/publish_verify.py out/records_pred.json MDs/40-agents/lab/stormer-records-order-statistics/records_pred.json` |
| `MDs/40-agents/lab/stormer-records-order-statistics/records_data.json` | `.venv/bin/python scripts/lab_stormer_records.py out/records_data.json` | 10 s | `msvw-all200twins.txt.gz`, `najman-oddsort.txt.gz` | `python3 scripts/publish_verify.py out/records_data.json MDs/40-agents/lab/stormer-records-order-statistics/records_data.json` |
| `MDs/40-agents/lab/stormer-tail-grid/tail_pred_0.005.json` | `.venv/bin/python scripts/stormer_tail_grid_predict.py out/tail_pred_0.005.json --delta 0.005` | 138 s | - | `python3 scripts/publish_verify.py out/tail_pred_0.005.json MDs/40-agents/lab/stormer-tail-grid/tail_pred_0.005.json` |
| `MDs/40-agents/lab/stormer-tail-grid/tail_pred_0.01.json` | `.venv/bin/python scripts/stormer_tail_grid_predict.py out/tail_pred_0.01.json --delta 0.01` | 59 s | - | `python3 scripts/publish_verify.py out/tail_pred_0.01.json MDs/40-agents/lab/stormer-tail-grid/tail_pred_0.01.json` |
| `MDs/40-agents/lab/stormer-tail-grid/tail_data.json` | `.venv/bin/python scripts/lab_stormer_tail_grid.py out/tail_data.json` | 11 s | `msvw-all200twins.txt.gz` | `python3 scripts/publish_verify.py out/tail_data.json MDs/40-agents/lab/stormer-tail-grid/tail_data.json` |
| `MDs/40-agents/lab/stormer-tail-dispersion/disp_pred.json` | `.venv/bin/python scripts/stormer_tail_dispersion_predict.py out/disp_pred.json` | 7 s | - | `python3 scripts/publish_verify.py out/disp_pred.json MDs/40-agents/lab/stormer-tail-dispersion/disp_pred.json` |
| `MDs/40-agents/lab/stormer-tail-dispersion/disp_data.json` | `.venv/bin/python scripts/lab_stormer_tail_dispersion.py out/disp_data.json` | 9 s | `msvw-all200twins.txt.gz` | `python3 scripts/publish_verify.py out/disp_data.json MDs/40-agents/lab/stormer-tail-dispersion/disp_data.json` |
| `MDs/40-agents/lab/stormer-largest-known/lk_pred.json` | `.venv/bin/python scripts/stormer_largest_known_predict.py out/lk_pred.json --delta 0.005 --sims 100000` | 56 s | `msvw-all200twins.txt.gz` | `python3 scripts/publish_verify.py out/lk_pred.json MDs/40-agents/lab/stormer-largest-known/lk_pred.json` |
| `MDs/40-agents/lab/stormer-largest-known/lk_data.json` | `.venv/bin/python scripts/lab_stormer_largest_known.py out/lk_data.json` | 6 s | `msvw-all200twins.txt.gz`, `newtwins_largest_collect.txt` | `python3 scripts/publish_verify.py out/lk_data.json MDs/40-agents/lab/stormer-largest-known/lk_data.json` |
| `MDs/40-agents/lab/stormer-tail-large-factors/lf_pred_0.01.json.gz` | `.venv/bin/python scripts/stormer_tail_large_factors_predict.py out/lf_pred_0.01.json --delta 0.01` | 1411 s (10 threads, eco), 4 GB RAM | - | `python3 scripts/publish_verify.py out/lf_pred_0.01.json MDs/40-agents/lab/stormer-tail-large-factors/lf_pred_0.01.json.gz` |
| `MDs/40-agents/lab/stormer-tail-large-factors/lf_pred_0.02.json.gz` | `.venv/bin/python scripts/stormer_tail_large_factors_predict.py out/lf_pred_0.02.json --delta 0.02` | 315 s (12 threads) | - | `python3 scripts/publish_verify.py out/lf_pred_0.02.json MDs/40-agents/lab/stormer-tail-large-factors/lf_pred_0.02.json.gz` |
| `MDs/40-agents/lab/stormer-tail-large-factors/lf_data.json` | `.venv/bin/python scripts/lab_stormer_tail_large_factors.py out/lf_data.json` | 6 s | `msvw-all200twins.txt.gz` | `python3 scripts/publish_verify.py out/lf_data.json MDs/40-agents/lab/stormer-tail-large-factors/lf_data.json` |
| `MDs/40-agents/lab/stormer-tail-pell/pell_pred_0.01.json` | `.venv/bin/python scripts/stormer_tail_pell_predict.py out/pell_pred_0.01.json --delta 0.01` | 153 s | - | `python3 scripts/publish_verify.py out/pell_pred_0.01.json MDs/40-agents/lab/stormer-tail-pell/pell_pred_0.01.json` |
| `MDs/40-agents/lab/stormer-tail-pell/pell_pred_0.02.json` | `.venv/bin/python scripts/stormer_tail_pell_predict.py out/pell_pred_0.02.json --delta 0.02` | 59 s | - | `python3 scripts/publish_verify.py out/pell_pred_0.02.json MDs/40-agents/lab/stormer-tail-pell/pell_pred_0.02.json` |
| `MDs/40-agents/lab/stormer-tail-pell/pell_data.json` | `.venv/bin/python scripts/lab_stormer_tail_pell.py out/pell_data.json` | 8 s | `msvw-all200twins.txt.gz` | `python3 scripts/publish_verify.py out/pell_data.json MDs/40-agents/lab/stormer-tail-pell/pell_data.json` |
| `MDs/40-agents/lab/stormer-tail-pell-calibration/cal_pred_0.01.json` | `.venv/bin/python scripts/stormer_tail_pell_predict.py out/cal_pred_0.01.json --delta 0.01 --regions 1000,300,100` | 185 s | - | `python3 scripts/publish_verify.py out/cal_pred_0.01.json MDs/40-agents/lab/stormer-tail-pell-calibration/cal_pred_0.01.json` |
| `MDs/40-agents/lab/stormer-tail-pell-calibration/cal_pred_0.02.json` | `.venv/bin/python scripts/stormer_tail_pell_predict.py out/cal_pred_0.02.json --delta 0.02 --regions 1000,300,100` | 90 s | - | `python3 scripts/publish_verify.py out/cal_pred_0.02.json MDs/40-agents/lab/stormer-tail-pell-calibration/cal_pred_0.02.json` |
| `MDs/40-agents/lab/stormer-tail-pell-calibration/cal_data.json` | `.venv/bin/python scripts/lab_stormer_tail_pell.py out/cal_data.json --pred MDs/40-agents/lab/stormer-tail-pell-calibration/cal_pred_0.01.json` | 8 s | `msvw-all200twins.txt.gz` | `python3 scripts/publish_verify.py out/cal_data.json MDs/40-agents/lab/stormer-tail-pell-calibration/cal_data.json` |
| `MDs/40-agents/lab/twin-smooth-pair-saddle/pair_pred.json` | `.venv/bin/python scripts/twin_smooth_pair_predict.py out/pair_pred.json` | 44 s | - | `python3 scripts/publish_verify.py out/pair_pred.json MDs/40-agents/lab/twin-smooth-pair-saddle/pair_pred.json` |
| `MDs/40-agents/lab/twin-smooth-pair-saddle/pair_data.json` | `.venv/bin/python scripts/lab_twin_smooth_pair_test.py --out out/pair_data.json` | 293 s | - | `python3 scripts/publish_verify.py out/pair_data.json MDs/40-agents/lab/twin-smooth-pair-saddle/pair_data.json` |
| `MDs/40-agents/lab/twin-smooth-pair-saddle/grid_fixed_0.01.json` | `.venv/bin/python scripts/twin_smooth_pair_grid.py fixed out/grid_fixed_0.01.json --ys 80,300,3000,30000 --lo 8 --hi 10 --delta 0.01` | 257 s | - | `python3 scripts/publish_verify.py out/grid_fixed_0.01.json MDs/40-agents/lab/twin-smooth-pair-saddle/grid_fixed_0.01.json` |
| `MDs/40-agents/lab/twin-smooth-pair-saddle/grid_fixed_0.02.json` | `.venv/bin/python scripts/twin_smooth_pair_grid.py fixed out/grid_fixed_0.02.json --ys 80,300,3000,30000 --lo 8 --hi 10 --delta 0.02` | 63 s | - | `python3 scripts/publish_verify.py out/grid_fixed_0.02.json MDs/40-agents/lab/twin-smooth-pair-saddle/grid_fixed_0.02.json` |

Notes on the rows:

- `split_check.json`: reads the published counts_pred_0.005.json.gz and records_data.json; pass --pred and --lists to use your reruns from out/.
- `yield_table.json`: reads the published counts_pred_0.005.json.gz and lk_data.json; pass --pred and --known to use your reruns from out/.
- `chm150-full.json.gz`: CHM search with base 150, a lower bound used only as a side check in records_data.json.

Written by another command in the table, next to its output: `stormer_pred.sieve.json` (compare: `python3 scripts/publish_verify.py out/stormer_pred.sieve.json MDs/40-agents/lab/stormer-counts/stormer_pred.sieve.json`).
