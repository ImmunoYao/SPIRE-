# Synthetic model-level AUCell input for a software smoke test only.
out <- file.path(getwd(), "examples", "work", "RA-Scores", "01_step1_prepare_inputs")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
models <- c("hsRA", "C&AIA", "CIA")
cells <- c("Macrophage", "Monocyte", "DC", "T cell", "FLS", "B cell")
d <- expand.grid(model_id = models, cell_type = cells, stringsAsFactors = FALSE)
for (j in seq_len(50L)) {
  x <- seq_len(nrow(d))
  d[[sprintf("HALLMARK_EXAMPLE_%02d", j)]] <-
    0.03 + ((x * ((j %% 9L) + 3L) + j * 17L) %% 97L) / 1000 +
    ifelse(d$model_id == "hsRA", 0.01, ifelse(d$model_id == "CIA", 0.005, 0))
}
write.csv(d, file.path(out, "model_equal_source_mean_AUCell.csv"), row.names = FALSE, quote = TRUE)
cat("Wrote synthetic 50-pathway profile input\n")
