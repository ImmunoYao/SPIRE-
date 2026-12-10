---
name: SPIRE
version: 1.1.0
description: Organize and audit SPIRE cross-species pathway benchmarking using released scripts and frozen methods.
---

# SPIRE AI-assisted workflow

## Role and input checks

AI may organize execution, verify fixed parameters, invoke scripts and help interpret outputs. Formal scores, correlations, permutations, P values and BH q values must come from auditable programs, never subjective LLM ratings. SPIRE is a common cross-species, cell-compartment and pathway framework; it does not presume C&AIA is superior to other models.

Require disease-state cell-level AUCell scores for all 50 specified Hallmark sets, stable cell IDs, source IDs, biological sample IDs and cell-type labels. Verify the pathway manifest and SHA-256; do not silently substitute another GMT. Check duplicate IDs, non-finite values, sample counts, source labels and missing compartments. `GPI` in frozen output maps to manuscript `GIA`; STIA monocytes must not be imputed. Obtain authorization for controlled data and do not publish their raw or derived values.

## Fixed workflow

1. Step 1: harmonize AUCell inputs; average cells within sample, samples equally within source, and sources equally where applicable.
2. Step 2: z-score **each pathway across all annotated cell types within each disease context**. Original background O is the frozen baseline.
3. Step 3: compute Spearman correlations of human and mouse 50-pathway vectors over all annotated pairs; state candidate spaces for matched correlations and ranks.
4. Step 4: use seed `20260623`, 1,000 pairwise pathway-label permutations with two-sided plus-one P values, and 10,000 global cell-label permutations with one-sided plus-one P values. Apply BH to all finite pairwise P values within each mouse model **before** matched display filtering.
5. Steps 5–8: figures, pathway contributions, original sensitivity and final summaries. Step 5 consumes Step 4 within-model q values; it must never re-adjust matched pairs alone.

`SPIRE R/` contains scientific analysis code. `scripts/` contains new path and example wrappers. Output to a writable new folder; never alter frozen results to pass a check.

## Executed robustness checks

- **R0:** Verify signs of human-z × mouse-z contributions. Positive products may reflect both relative-high or both relative-low, not necessarily activation.
- **R1:** Compare original O, five-compartment A, and common four-compartment B normalization backgrounds. State candidate spaces and avoid a universal ranking.
- **R2:** Matched rho minus the mean of three mismatched candidate rhos in the R1-B four-compartment space. Descriptive only.
- **R3:** Mouse sample profiles against a fixed human R1-B reference and fixed normalization. Observed ranges are not confidence intervals.
- **R5:** Downsample 100 times per eligible model/compartment/fraction; target 100%, 75% and 50% of the smallest source-by-sample stratum, excluding targets below 20. Repeats measure computational stability, not biological replication.

R4 was not required by final QC; R6 was removed from the executed V1.4.1 scope. Do not present either as completed. Do not change seed, permutation counts, statistical families or normalization to improve significance.

## Output and interpretation

Preserve script filenames and record command, R `sessionInfo()`, input checksums, parameter manifest, timestamp and output checksums. Keep examples separate from scientific outputs. Interpret results as relative pathway-organization concordance in available datasets; account for uneven source/sample support and the normalization background. AI review and permutation significance do not constitute independent experimental validation.
