# Synthetic scoring and permutation test; runs from repository root.
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
code <- file.path(root, "SPIRE R")
analysis_dir <- file.path(root, "examples", "work")
input <- file.path(analysis_dir, "RA-Scores", "01_step1_prepare_inputs", "model_equal_source_mean_AUCell.csv")
if (!file.exists(input)) stop("Run Rscript examples/generate_example.R first")
Sys.setenv(SPIRE_ANALYSIS_DIR = analysis_dir, SPIRE_CODE_DIR = code)
RUN_STEP5_AFTER <- FALSE
for (n in 2:4) {
  name <- list.files(code, pattern = sprintf("^%02d_step%d_.*[.]R$", n, n), full.names = TRUE)
  if (length(name) != 1L) stop("Missing Step ", n)
  message("Example: ", basename(name))
  source(name, local = new.env(parent = globalenv()))
}
writeLines(capture.output(sessionInfo()), file.path(analysis_dir, "example_sessionInfo.txt"))
