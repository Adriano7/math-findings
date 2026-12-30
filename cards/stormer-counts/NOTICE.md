# Licences and third-party content

Our code (`scripts/`) is under the MIT License (`LICENSE`). The card text, the method pages, the
visualization and our data files are under CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Some shipped files
contain content made by others; it keeps its own licence:

- the 17 terms a(20)-a(36) of OEIS A002071, in `scripts/lab_stormer_records.py`, `scripts/lab_stormer_increments.py`, `stormer-counts--en.html`, `MDs/40-agents/lab/stormer-counts-grid-predictions/split_check.json`. Source: https://oeis.org/A002071 (JSON answer of the OEIS search, 2026-10-10). Licence: CC BY-SA 4.0.
- the largest 199-smooth twins for each B, as integers, in `MDs/40-agents/lab/stormer-records-order-statistics/records_data.json`, `MDs/40-agents/lab/stormer-largest-known/lk_data.json`, `MDs/40-agents/lab/stormer-counts-grid-predictions/yield_table.json`. Source: all200twins.txt from https://doi.org/10.5281/zenodo.18234089, gzip-compressed. Licence: MIT.
- the largest known smooth twins for B < 550, as integers, in `MDs/40-agents/lab/stormer-largest-known/lk_data.json`, `MDs/40-agents/lab/stormer-counts-grid-predictions/yield_table.json`. Source: https://doi.org/10.5281/zenodo.18234089. Licence: MIT.
- log2 of the known largest twins a(n), n <= 37, of OEIS A002072, in `MDs/40-agents/lab/stormer-records-order-statistics/records_pred.json`. Source: https://oeis.org/A002072/b002072.txt (2026-10-10). Licence: CC BY-SA 4.0.
- one control value from the list of odd x with x^2 - 1 97-smooth (the same twin as in the 199-smooth list), in `MDs/40-agents/lab/stormer-records-order-statistics/records_data.json`. Source: list of odd x with x^2 - 1 97-smooth from web.math.pmf.unizg.hr/~fnajman/ (Luca-Najman), gzip-compressed. Licence: none stated, not redistributed.

Terms marked CC BY-SA 4.0 are reproduced as facts with attribution; they keep that licence inside
files that are otherwise under MIT or CC BY 4.0.

MIT License notice for the content from `msvw-all200twins.txt.gz`, `newtwins_largest_collect.txt`:

```
Copyright (c) 2026 Erik Mulder, Bruno Sterner, Wessel van Woerden (creators of the Zenodo record, which gives no separate copyright line)

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

Most of the code and text was written with AI help. In some jurisdictions such material may not be
protected by copyright; the licences above grant permission to the extent that rights exist.
