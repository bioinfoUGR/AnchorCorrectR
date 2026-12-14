# anchorCorrectR News

## anchorCorrectR 1.1.0

* **Replicate ComBat** via `correct_replicate_combat()` /
  `anchor_correct(method = "replicate_combat")`: batch location (and optional
  scale) estimated from cross-batch replicate anchors, with gene-wise empirical
  Bayes shrinkage. Location-only correction is the default
  (`mean_only = TRUE`).
* Package correction methods: `shift` and `replicate_combat`.
* README SEQC benchmarks updated (including comparison to `sva::ComBat_seq`).

## anchorCorrectR 1.0.0

* First stable release.
* Location-shift correction via `correct_shift()` /
  `anchor_correct(method = "shift")` with `center = "mean"` or `"median"`.
* Assessment utilities (`assess_correction()`, MDS helpers) and QC helpers
  (outliers, sex mismatch, VCF concordance, FASTQ bootstrap).
* Package documentation, vignette, and unit tests.

## anchorCorrectR 0.99.0

* Initial public development version prepared for GitHub and Bioconductor
  submission.
