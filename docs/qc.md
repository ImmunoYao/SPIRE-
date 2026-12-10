# v1.1.0 release QC (2026-12-10, Asia/Shanghai)

| Check | Result | Evidence and limit |
|---|---|---|
| R syntax | PASS | All 26 released R files parsed without error under R 4.6.2. |
| Personal paths and credential strings | PASS for uploaded files | Staged text scan found no Windows personal absolute path, credential assignment or token value. Private build helpers and frozen inputs are excluded. |
| Fixed RA parameters | PASS | Seed 20260623; pairwise 1,000; global 10,000; plus-one P values. Step 5 now copies the Step 4 within-model all-finite-pair BH q values. |
| Synthetic core scoring | PASS | Steps 2–4 ran end to end on 50-pathway synthetic input with R 4.6.2 and data.table 1.18.6.1. `tests/check_example.R` independently verified column means/sds, one Spearman correlation, permutation counts, minimum attainable P values and within-model BH. |
| Frozen R0–R3 consistency | PASS | Re-executed portable R0/R1/R2 and R3 scripts on approved frozen inputs; all 11 comparable CSV output files have SHA-256 equality to the frozen results. |
| R5 rerun | NOT RUN | Prior frozen QC verified 44 eligible levels and 4,400 repeat seeds; full cell-level rerun was outside this code-release QC. R5 source parses successfully. |
| Full Step 1 and Step 5–8 execution | NOT RUN | Controlled/nonpublic Step 1 inputs were not included. `ggplot2` was unavailable in the current recovery environment, so figure-producing steps were parsed but not executed. Install and record a compatible version for a new run. |
| IBD full execution | NOT RUN | IBD scripts parse, and their configured data accessions and permutation counts were checked. Input data and `ggplot2` were unavailable for a full rerun. |
| Original environment and GMT identity | UNVERIFIED | R 4.6.2/data.table 1.18.6.1 describe the recovery reproduction, not necessarily the original run. Versioned local GMT hashes identify recovered files, not a historical original-run checksum. |
| Manuscript scope | CHECKED WITH LIMIT | The latest available December 1 manuscript names 1,000/10,000 permutations and original sensitivity analyses; it does not claim R4 or R6 were executed. It does not explicitly enumerate R0/R1/R2/R3/R5 in STAR Methods. No manuscript file was changed. |

This is a **code release with declared runtime and input limitations**, not a claim of full raw-data reanalysis. The synthetic example has no scientific interpretation and does not replace frozen analysis outputs. Earlier final QC and execution records remain the authority for R5 and the submitted numerical results.
