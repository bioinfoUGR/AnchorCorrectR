# anchorCorrectR News

## anchorCorrectR 1.1.0

* **Breaking:** removed legacy `method = "combat"` /
  `correct_combat_anchor()` and the short-lived `combat_improved` /
  `new_aware_combat` APIs.
* New primary ComBat-style method: **Replicate ComBat**
  (`method = "replicate_combat"` / `correct_replicate_combat()`;
  renamed from short-lived `paired_combat`).
  Batch location is estimated from paired replicate differences, with
  gene-wise empirical Bayes; location-only by default (`mean_only = TRUE`).
* Package methods are now `shift` and `replicate_combat` (plus external
  `sva::ComBat_seq` in README benchmarks).

## anchorCorrectR 1.0.2

* Introduced `combat_improved` (superseded by `replicate_combat` in 1.1.0).

## anchorCorrectR 1.0.1

* Brief `new_aware_combat` experiment (removed).

## anchorCorrectR 1.0.0

* First stable release.
* Location-shift correction via `correct_shift()` / `anchor_correct(method = "shift")`
  with `center = "mean"` or `center = "median"`.
* Assessment utilities (`assess_correction()`, MDS helpers) and QC helpers
  (outliers, sex mismatch, VCF concordance, FASTQ bootstrap).
* Package documentation, vignette, and unit tests.

## anchorCorrectR 0.99.0

* Initial public development version prepared for GitHub and Bioconductor submission.
