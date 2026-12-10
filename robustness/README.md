# Executed V1.4.1 robustness analyses

These R files are copied from the executed V1.4.1 scripts, with only their hard-coded analysis root, frozen-input root and output root changed to environment variables. Their numerical formulas, thresholds and seeds are retained. `run_R0_R2_v141.R` performs R0, R1 and R2; run it before R3 and R5.

| Check | Script | Frozen method |
|---|---|---|
| R0 contribution sign | `run_R0_R2_v141.R` | Human and mouse z-score sign audit, no score changes |
| R1 normalization background | `run_R0_R2_v141.R` | O original, A five benchmark, B common four cell types |
| R2 matched advantage | `run_R0_R2_v141.R` | R1-B matched rho minus mean of three mismatched candidate rhos |
| R3 sample dispersion | `run_R3_v141.R` | Fixed human reference and fixed R1-B centering/scaling |
| R5 cell-number sensitivity | `run_R5_v141.R` | 100 repeats at 100%, 75%, 50% of smallest source-sample stratum; target at least 20 |

Set `SPIRE_FROZEN_INPUT_DIR` to a directory containing `generated_step1/` and `generated_step2/` from approved frozen inputs. Set `SPIRE_OUTPUT_ROOT` to a fresh writable directory. `SPIRE_ANALYSIS_ROOT` is optional context; no source files are modified. R5 also requires approved `generated_step1/harmonized_cell_level_AUCell.csv`. Do not upload controlled data or R5 per-cell outputs. The frozen final QC found no need for R4 and the execution scope removed R6; neither is represented as completed.
