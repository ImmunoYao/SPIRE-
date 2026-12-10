# Input and output contract

## Formal Step 1 input

Set `SPIRE_ANALYSIS_DIR` to a writable output directory and `SPIRE_AUCELL_DIR` to the directory containing the seven approved cell-level AUCell CSVs. Step 1 searches recursively for exactly one file for each case-insensitive pattern:

| Role | Filename pattern | Source ID |
|---|---|---|
| Human FLS | `^GSE109449.*hallmark50.*\.csv$` | `GSE109449_FLS` |
| Human infiltrating | `^GAS003842.*hallmark50.*\.csv$` | `GAS003842_infiltrating` |
| STIA FLS | `^GSE129087.*hallmark50.*\.csv$` | `GSE129087_FLS` |
| STIA infiltrating | `^GSE254560.*hallmark50.*\.csv$` | `GSE254560_infiltrating` |
| GIA | `^GSE184609.*hallmark50.*\.csv$` | `GSE184609` |
| CIA | `^GSE192504.*hallmark50.*\.csv$` | `GSE192504` |
| C&AIA | `C.*AIA.*Disease.*hallmark50.*\.csv$` | `C&AIA` |

Inputs must contain 50 `HALLMARK_` pathway columns with finite AUCell scores and the dataset-specific cell, sample and cell-type fields parsed by Step 1. Check Step 1's `standardize_*` functions against local authorized files before execution; source schemas vary. Do not relabel `GAS003842` as `HRA003842` without source confirmation. Step 1 retains all selected cells after upstream AUCell filtering and records sample/source aggregation tables.

## Minimal example

`examples/generate_example.R` creates a **synthetic model-level** Step 1 output with `model_id`, `cell_type` and 50 `HALLMARK_EXAMPLE_` numeric columns. It starts at Step 2, so it does not test dataset-specific Step 1 parsing, ortholog mapping or AUCell. `scripts/run_example.R` writes Step 2 z-scores, Step 3 correlations and Step 4 permutation results under `examples/work/RA-Scores/`. An illustrative output header is in `examples/output_columns.csv`; actual generated values have no biological meaning.

## Formal outputs

The eight scripts create `RA-Scores/01_step1_prepare_inputs/` through `RA-Scores/08_step8_final_summary_and_radar/` under `SPIRE_ANALYSIS_DIR`. Steps 2/3 read the preceding step's CSVs. Step 4 exports pairwise and global empirical tests, and Step 5 uses the within-model all-pair BH q values. R0/R1/R2, R3 and R5 write to separate folders under `SPIRE_OUTPUT_ROOT`. Save output hashes and `sessionInfo()` beside each run.
