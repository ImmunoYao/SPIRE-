# Assert independent mathematical properties of the synthetic Step 2–4 run.
base <- file.path(getwd(), "examples", "work", "RA-Scores")
z <- read.csv(file.path(base, "02_step2_make_profiles", "zscore_model_profiles_wide.csv"), check.names = FALSE)
c <- read.csv(file.path(base, "03_step3_correlation_matrices", "all_hsRA_vs_mouse_spearman_long.csv"), check.names = FALSE)
p <- read.csv(file.path(base, "04_step4_permutation_tests", "pairwise_pathway_permutation_results.csv"), check.names = FALSE)
g <- read.csv(file.path(base, "04_step4_permutation_tests", "global_matched_vs_mismatched_permutation.csv"), check.names = FALSE)
pathways <- grep("^HALLMARK_", names(z), value = TRUE)
stopifnot(length(pathways) == 50L, nrow(z) == 18L, nrow(c) == 72L)
for (model in unique(z$model_id)) {
  m <- as.matrix(z[z$model_id == model, pathways])
  stopifnot(max(abs(colMeans(m))) < 1e-12)
  stopifnot(max(abs(apply(m, 2, sd) - 1)) < 1e-12)
}
row <- c[1, ]
human <- unlist(z[z$model_id == "hsRA" & z$cell_type == row$human_cell_type, pathways], use.names = FALSE)
mouse <- unlist(z[z$model_id == row$mouse_model & z$cell_type == row$mouse_cell_type, pathways], use.names = FALSE)
stopifnot(abs(cor(human, mouse, method = "spearman") - row$spearman_rho) < 1e-12)
stopifnot(all(p$n_permutations == 1000L), all(g$n_permutations == 10000L))
stopifnot(all(p$p_value_two_sided >= 1 / 1001), all(g$p_value_greater >= 1 / 10001))
for (model in unique(p$mouse_model)) {
  x <- p[p$mouse_model == model, ]
  stopifnot(max(abs(p.adjust(x$p_value_two_sided, method = "BH") - x$q_value_BH_within_model)) < 1e-12)
}
cat("Synthetic Step 2–4 mathematical QC passed\n")
