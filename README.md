# math-findings

Numerical findings and calibrations in number theory, each published as a self-contained card: the claim, the evidence, open predictions, caveats, and everything needed to check it (scripts, data, checksums).

The work comes from a private research notebook run with AI agents and directed by a non-specialist in mathematics. Nothing here is peer reviewed. Each card says what is proved, what is conditional, and what is only consistent with the data. How we work, and the limits of that method: [methods/working-protocol.md](methods/working-protocol.md).

## Cards

| card | kind |
|---|---|
| [Flint Hills partial sums from the continued fraction of π](cards/pi-sin-records/card.md) | calibration |
| [How many smooth twins are there? A model for Størmer's problem](cards/stormer-counts/card.md) | finding |

Kinds: a *finding* is our own result; a *calibration* shows that our method reproduces something already known.

## Layout

- `cards/<card>/card.md` - the card.
- `cards/<card>/scripts/` - the code, copied unchanged from the working repository, with all local imports.
- `cards/<card>/MDs/40-agents/lab/...` - the data files. The scripts read their inputs from this path relative to their own folder, so the card keeps it.
- `cards/<card>/REPRODUCE.md` - setup, commands, run times and how to compare a rerun with the published files.
- `cards/<card>/EXTERNAL.md` - files made by others that you download yourself, with sources and checksums.
- `cards/<card>/NOTICE.md` - licences of content made by others inside shipped files.
- `cards/<card>/MANIFEST.sha256`, `CANONICAL.sha256`, `EXTERNAL.sha256` - checksums.
- `methods/` - method pages shared by several cards.
- `MANIFEST.sha256` (root) - checksums of the files at the root and of the method pages; check with `sha256sum -c MANIFEST.sha256` from the root.

## Check a card

From a card directory:

```
python3 scripts/publish_verify.py
```

This checks every shipped file against `MANIFEST.sha256` and any external files you have downloaded against `EXTERNAL.sha256`. To rerun a result, follow `REPRODUCE.md`.

## Errors and citation

Found an error in a card? Open an issue with the template "Report an error in a card". Questions, ideas and your own computations (for example N(B) for B > 199) are welcome in Discussions. Each card has a version (`MAJOR.MINOR`, date of publication) and a "How to cite" line; `CITATION.cff` cites the repository as a whole. Releases are archived on Zenodo: cite all versions with [doi:10.5281/zenodo.25787928](https://doi.org/10.5281/zenodo.25787928) (always the latest release), or release v1.0 with [doi:10.5281/zenodo.25787929](https://doi.org/10.5281/zenodo.25787929). A new minor version changes only wording; a new major version changes a number, a data file or a script.

## Licence

Code: MIT (`LICENSE`). Text, visualizations and our data: CC BY 4.0 (`LICENSE-CC-BY-4.0.txt`). Content made by others keeps its own licence, listed in each card's `NOTICE.md`.
