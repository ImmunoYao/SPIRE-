# SPIRE

SPIRE (Synovial Pathway Immune-subpopulation RA-resemblance Evaluation) compares relative Hallmark pathway activity across human rheumatoid arthritis and mouse arthritis synovial cell compartments. It provides a common cross-species, cell-type and pathway-level evaluation framework. It does not rank one animal model as universally best or infer disease-induced activation from disease-state-only profiles.

## Method

Cell-level AUCell scores for 50 MSigDB Hallmark sets are averaged within biological sample, then equally across samples within source, then equally across sources where applicable. For each disease context and pathway, model-level means are z-scored across **all annotated cell types** in that context. Human–mouse cell-type profiles are compared with Spearman correlations over 50 pathways. Pairwise pathway-label tests use **1,000** permutations and two-sided plus-one P values. Global cell-label tests use **10,000** permutations and one-sided plus-one P values. Seed: `20260623`. Pairwise BH adjustment is applied to all finite human–mouse pairs **within each model before matched-pair display filtering**.

These comparisons concern relative pathway organization among included cell types. They do not estimate biological-sample uncertainty or establish disease specificity. See [methods and limitations](docs/methods_and_limits.md) and the [release QC record](docs/qc.md).

## Repository layout

| Path | Role |
|---|---|
| `SPIRE R/` | Released Step 1–8 scientific analysis scripts, with portable path configuration and canonical Step 5 BH display |
| `robustness/` | Executed R0/R1/R2/R3/R5 scripts adapted for external input and output paths |
| `ibd/` | Cross-disease IBD scripts with portable paths; original IBD analysis parameters remain in code |
| `scripts/` | New public run wrappers, distinct from scientific analysis scripts |
| `config/` | Fixed parameters and accession manifest |
| `resources/` | Hallmark provenance and checksums; no GMT gene-member files |
| `examples/` | Synthetic input and outputs with no scientific interpretation |

## Install and Quick Start

The **recovery reproduction** of Steps 1–3 used R 4.6.2 and data.table 1.18.6.1. These are documented recovery versions, not verified versions of the original analysis environment. Steps 1–4 require `data.table`; Steps 5–8 and IBD graphics also require `ggplot2`. Upstream AUCell packages and version limits are listed in [environment](docs/environment.md). Record `sessionInfo()` for each new run.

From repository root, install required packages for your R installation, then run:

```sh
Rscript examples/generate_example.R
Rscript scripts/run_example.R
```

This executes Steps 2–4 on synthetic 50-pathway model profiles and writes output under `examples/work/RA-Scores/`. The fixed permutation counts remain 1,000 and 10,000. Example scores and P values are not biological results. For approved real data, set `SPIRE_ANALYSIS_DIR` to a writable analysis directory and `SPIRE_AUCELL_DIR` to seven dataset-level cell-AUCell CSVs, then run `Rscript scripts/run_core.R`. See [input format](docs/input_format.md) for schema and source-specific file rules. Controlled data require separate authorization and are never part of this repository.

## Robustness

R0 checks contribution signs; R1 varies normalization background; R2 measures matched-cell advantage; R3 reports observed sample dispersion; R5 assesses sensitivity to cell numbers. R4 was not required by final QC and R6 was removed from the V1.4.1 scope; neither is described as completed. See [robustness details](robustness/README.md). The IBD workflow uses its own seed and input rules; set `SPIRE_IBD_DIR` and run `Rscript scripts/run_ibd.R` from the repository root.

## Data and citation

Public sources and accessions are in [config/accessions.csv](config/accessions.csv). The frozen `GAS003842` label and `HRA003842` correspondence are unresolved; no controlled data or derivative is distributed. [Hallmark provenance](resources/hallmark.md) gives the filenames and SHA-256 hashes. Obtain gene members from [official MSigDB releases](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/). See [CITATION.cff](CITATION.cff) for software citation metadata; no manuscript DOI or publication status is asserted. A code license has not yet been granted; contact the authors before reuse beyond applicable law.
