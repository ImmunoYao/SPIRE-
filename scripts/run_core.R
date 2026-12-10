# Public execution wrapper; original scientific calculations live in SPIRE R/.
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
code <- file.path(root, "SPIRE R")
if (!file.exists(file.path(code, "01_step1_prepare_inputs.R"))) stop("Run from the repository root")
analysis_dir <- Sys.getenv("SPIRE_ANALYSIS_DIR", unset = "")
if (!nzchar(analysis_dir)) stop("Set SPIRE_ANALYSIS_DIR to a writable analysis directory")
Sys.setenv(SPIRE_CODE_DIR = code)
RUN_STEP5_AFTER <- FALSE
for (n in 1:8) {
  name <- list.files(code, pattern = sprintf("^%02d_step%d_.*[.]R$", n, n), full.names = TRUE)
  if (length(name) != 1L) stop("Expected one Step ", n, " script")
  message("Running ", basename(name))
  source(name, local = new.env(parent = globalenv()))
}
writeLines(capture.output(sessionInfo()), file.path(analysis_dir, "spire_sessionInfo.txt"))
