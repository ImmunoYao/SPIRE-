# Public IBD execution wrapper; scientific calculations live in ibd/.
root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
code <- file.path(root, "ibd")
if (!file.exists(file.path(code, "IBD_00_config.R"))) stop("Run from the repository root")
analysis_dir <- Sys.getenv("SPIRE_IBD_DIR", unset = "")
if (!nzchar(analysis_dir)) stop("Set SPIRE_IBD_DIR to a writable analysis directory")
Sys.setenv(SPIRE_IBD_CODE_DIR = code)
for (n in 1:8) {
  name <- list.files(code, pattern = sprintf("^IBD_%02d_step%d_.*[.]R$", n, n), full.names = TRUE)
  if (length(name) != 1L) stop("Expected one IBD Step ", n, " script")
  message("Running ", basename(name))
  source(name, local = new.env(parent = globalenv()))
}
writeLines(capture.output(sessionInfo()), file.path(analysis_dir, "ibd_sessionInfo.txt"))
