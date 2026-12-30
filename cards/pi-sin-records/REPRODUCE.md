# Reproduce

Everything below runs from this card directory. Tested with Python 3.10.12 on a 6-core / 12-thread
desktop; the times in the table come from that machine.

The data sit under `MDs/40-agents/lab/...` because the scripts are copied unchanged from the working
repository and read their inputs from that path, relative to their own folder.

1. Set up Python with the pinned versions (a newer numpy could change results):

   ```
   python3 -m venv .venv
   .venv/bin/pip install -r requirements-lab.txt
   ```

2. This card needs no external files.

3. Check that the files are the published ones:

   ```
   python3 scripts/publish_verify.py
   ```

4. Rerun any result and compare it with the published file. Create the output folder first
   (`mkdir -p out`).

   The comparison uses a canonical hash: sha256 of the decompressed content; for JSON the keys
   `seconds`, `seconds_grid`, `total_seconds`, `workers` are removed at every level and
   `json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False)` is hashed as UTF-8.
   `scripts/publish_verify.py` implements exactly this, so a rerun that differs only in timing matches.

| published file | command | time | needs | compare |
|---|---|---|---|---|
| `MDs/40-agents/lab/pi-sin-records/pi_pred.json` | `.venv/bin/python scripts/pi_sin_records_predict.py out/pi_pred.json` | 12 s | - | `python3 scripts/publish_verify.py out/pi_pred.json MDs/40-agents/lab/pi-sin-records/pi_pred.json` |
| `MDs/40-agents/lab/pi-sin-records/tail.json` | `.venv/bin/python scripts/pi_flint_hills_tail.py out/tail.json` | 10 s | - | `python3 scripts/publish_verify.py out/tail.json MDs/40-agents/lab/pi-sin-records/tail.json` |
| `MDs/40-agents/lab/pi-sin-records/pi_data.json` | `.venv/bin/python scripts/lab_pi_sin_records.py out/pi_data.json --nmax 1e10 --block 1e7` | 30 s (12 threads) | - | `python3 scripts/publish_verify.py out/pi_data.json MDs/40-agents/lab/pi-sin-records/pi_data.json` |
| `MDs/40-agents/lab/pi-sin-records/pi_data_25000.json` | `.venv/bin/python scripts/lab_pi_sin_records.py out/pi_data_25000.json --nmax 25000 --block 25000` | 3 s | - | `python3 scripts/publish_verify.py out/pi_data_25000.json MDs/40-agents/lab/pi-sin-records/pi_data_25000.json` |
| `MDs/40-agents/lab/pi-sin-records/external_compare.json` | `.venv/bin/python scripts/pi_sin_records_external.py out/external_compare.json` | 3 s | - | `python3 scripts/publish_verify.py out/external_compare.json MDs/40-agents/lab/pi-sin-records/external_compare.json` |
| `MDs/40-agents/lab/pi-sin-records/lower_bound.json` | `.venv/bin/python scripts/pi_flint_hills_lower_bound.py out/lower_bound.json` | 15 min (10 threads, eco); --check "" skips the re-summation of (10^5, 10^10] and takes about 40 s | - | `python3 scripts/publish_verify.py out/lower_bound.json MDs/40-agents/lab/pi-sin-records/lower_bound.json` |
| `MDs/40-agents/lab/pi-sin-records/saturation.json` | `.venv/bin/python scripts/pi_sin_records_saturation.py out/saturation.json` | 27 s | - | `python3 scripts/publish_verify.py out/saturation.json MDs/40-agents/lab/pi-sin-records/saturation.json` |

Notes on the rows:

- `tail.json`: always reads the published pi_data.json, not a rerun in out/; it matches when the pi_data.json rerun matches.
- `external_compare.json`: reads the published pi_data.json, pi_data_25000.json, pi_pred.json and tail.json; pass --data, --small, --pred and --tail to use your reruns from out/.
- `lower_bound.json`: reads the published pi_data.json, external_compare.json and saturation.json; pass --data, --external and --saturation to use your reruns from out/.
- `saturation.json`: reads the published pi_data.json, pi_pred.json and external_compare.json; pass --data, --pred and --external to use your reruns from out/.
