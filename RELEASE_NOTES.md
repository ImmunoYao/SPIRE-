# SPIRE v1.1.0

This release aligns the public SPIRE code with the C&AIA manuscript's frozen analytical definitions. It preserves the eight-step pipeline, seed `20260623`, 1,000 pairwise and 10,000 global permutations, plus-one empirical P values, and within-model BH adjustment over all finite human–mouse pairs before matched-pair display.

## Added

- Executed V1.4.1 robustness scripts for R0 contribution signs, R1 normalization backgrounds, R2 matched-cell advantage, R3 sample dispersion and R5 cell-number sensitivity. Final QC did not require R4; R6 was removed from the executed scope.
- IBD cross-disease scripts, external path wrappers, fixed parameter and accession manifests, a synthetic 50-pathway example, input/output documentation and a revised AI Skill.
- Hallmark human and mouse v2026.1 filenames and SHA-256 hashes of recovered local copies, with official download locations. Gene-member GMT files are not redistributed.

## Corrected

- Replaced personal absolute paths in public scripts with explicit environment variables.
- Step 5 now uses the Step 4 within-model all-finite-pair BH q values for matched display, in accordance with the frozen submitted analysis, instead of recalculating BH on matched pairs alone.

## Validation and limits

All 26 released R files passed syntax parsing. Synthetic Steps 2–4 completed and passed mathematical assertions. R0/R1/R2/R3 reruns on approved frozen inputs produced 11 CSVs byte-identical to frozen outputs. Full Step 1, figure-producing Steps 5–8, IBD and R5 were not rerun for this code release; these require approved inputs and/or currently unavailable `ggplot2`. R 4.6.2 and data.table 1.18.6.1 describe the recovered reproduction environment, not a verified original-run environment. The exact GMT file identity used in original AUCell runs remains unverified. Details: `docs/qc.md`.

The v1.0.0 tag and release remain available. This release does not distribute controlled-access data or claim a manuscript DOI or acceptance status.
