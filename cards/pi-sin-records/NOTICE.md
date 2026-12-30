# Licences and third-party content

Our code (`scripts/`) is under the MIT License (`LICENSE`). The card text, the method pages, the
visualization and our data files are under CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Some shipped files
contain content made by others; it keeps its own licence:

- the value of the Flint Hills sum from OEIS A400905 (30 digits), in `scripts/pi_flint_hills_tail.py`, `MDs/40-agents/lab/pi-sin-records/tail.json`, `scripts/pi_flint_hills_lower_bound.py`, `MDs/40-agents/lab/pi-sin-records/lower_bound.json`, `scripts/pi_sin_records_saturation.py`, `MDs/40-agents/lab/pi-sin-records/saturation.json`, `pi-sin-records--en.html`, `card.md`. Source: https://oeis.org/A400905. Licence: CC BY-SA 4.0.
- the partial sums of the Flint Hills series for N = 10^6 ... 10^10 printed on bigcompute.science (14 decimals), quoted as facts, in `scripts/pi_sin_records_external.py`, `MDs/40-agents/lab/pi-sin-records/external_compare.json`, `card.md`. Source: https://bigcompute.science/experiments/flint-hills-series/. Licence: not stated on the page.
- the reference output 30.314520404 for N = 25 000 from the Haskell wiki, quoted as a fact, in `scripts/pi_sin_records_external.py`, `MDs/40-agents/lab/pi-sin-records/external_compare.json`, `card.md`. Source: https://wiki.haskell.org/Shootout/Partial_sums. Licence: HaskellWiki licence (permissive).

Terms marked CC BY-SA 4.0 are reproduced as facts with attribution; they keep that licence inside
files that are otherwise under MIT or CC BY 4.0.

Most of the code and text was written with AI help. In some jurisdictions such material may not be
protected by copyright; the licences above grant permission to the extent that rights exist.
