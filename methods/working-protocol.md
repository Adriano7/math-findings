# How we work

This page describes the working method behind every card. It is a description, not evidence: a reader cannot check from outside in what order we did things. The evidence for each claim is on its card, in what a reader can check: data published by others, model constants that are derived rather than fitted, and results that reproduce from the shipped scripts.

## Who does the work

The cards come from a small private research notebook run with AI agents (Claude) and directed by a non-specialist in mathematics. Agents read papers, write and run the scripts, and draft the notes. Nobody with a background in number theory has reviewed the cards. Each card ships with its scripts, data and checksums instead.

## Steps for a numerical claim

A numerical claim is a formula, a heuristic, a predicted deviation from a limit law or an explanation of a mismatch. Each one goes through these steps:

1. **Theory first.** Check whether the literature already gives a formula or a prediction for the quantity, and whether a faster-than-brute-force algorithm exists. A prediction from a published formula is stronger than one from our own heuristic.
2. **Predictions written down before the measurement.** We record the claim, the numbers it gives (computed from the model only, with no data from the range to be measured), a competing hypothesis where one exists, the data range and how it is binned, and numerical criteria for the verdict. The criteria sit above the expected statistical noise and below the difference between the hypotheses. This record is a separate commit in our private repository, made before the measurement script exists.
3. **Measurement.** A deterministic script, checked by brute force on a small range and, where possible, against at least one published value (OEIS, a paper). Agreement with an older script alone is not enough, because both could share an error.
4. **Results and verdict.** Results go below the predictions, which stay unchanged byte for byte. A failed prediction is reported as fully as a successful one.
5. **Effects found afterwards** are labelled as found after the measurement. They become claims only after their own test of this kind.

## Scripts and data

- Scripts behind recorded results are frozen. A bug found later goes into a docstring note and a warning that the script prints at start; the fix goes into a new version. The new version first reproduces the stored output of the old one on the old range.
- Results are stored as JSON; the command that produced each file is in the card's `REPRODUCE.md`. A card ships these files, the scripts with all local imports, the pinned package versions, and canonical hashes that let a reader compare a rerun with the published file.

## Literature reviews

A claim is called new only after a logged search: date, languages (at least English, French, German, Russian and Polish), places searched, queries, and for each paper found the level of reading (full text, abstract, review, secondary description). "New" means only that we found no counterpart. The agents may know literature from training, so a missed reference is possible.

## Review before release

Before a card is released, the package a reader downloads is read by four critic roles: a referee in the card's field, a reader who reruns the numbers from the shipped files, a reader from the card's intended audience, and a release engineer who checks that the package is complete and reproducible. A defender then checks each finding, recomputes the numbers it rests on and rejects the findings that do not hold. All five are AI models (Claude). They see only the package: no private notes, no git history, no web. Every finding gets a severity; a card is released only when no blocker or major finding is open, and minor findings are fixed or set aside with a reason. After fixes a separate verifier checks each one on a fresh build; a fix that only changes wording in a minor finding may be closed without the verifier when the shipped data, the scripts and every number in the text stay the same. This review is not a substitute for a specialist: the critics are models of the same kind as the agents that wrote the card and may share their blind spots.

## Limits of this method

- **Order of work.** A reader cannot verify that predictions came before the data. Commits can be written after the fact, and a test can be repeated until one passes. When a claim fails, we report the failure and test a revised claim as a new claim, but a reader has only our word for that, so nothing on a card rests on it.
- **Known data.** Some comparisons use data that existed before our predictions, and we may have seen part of them. Cards therefore describe each data set by its status (proved, conditional, lower bound, largest known), not by when we looked at it.
- **Selection.** We test many leads and only some become cards. Each card lists its open discrepancies, but the leads that went nowhere are not published.
- **Open discrepancies are part of the claim.** We do not try to answer everything. Where a model fails, the card says so in its claim, so that others can take the lead further; a card that looks complete may simply not have been tested hard enough.
- **Agreement is not proof.** Matching numbers show that a model is consistent with the data in the measured range. Nothing on a card is a theorem unless it cites one.
