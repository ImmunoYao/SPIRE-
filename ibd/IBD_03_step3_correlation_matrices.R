source(file.path(Sys.getenv("SPIRE_IBD_CODE_DIR", unset="ibd"), "IBD_00_config.R"))

z_profiles <- read_required(file.path(TABLE_DIR, "zscore_model_profiles_wide.csv"))
pathways <- read_required(file.path(TABLE_DIR, "shared_hallmark_pathways.csv"))$pathway

cor_long <- make_correlation_long(z_profiles, pathways)
cor_summary <- summarize_correlations(cor_long)
matched_cor <- cor_summary$matched
self_rank <- cor_summary$self_rank
model_summary <- cor_summary$model_summary

for (mid in MOUSE_MODELS) {
  mat_dt <- dcast(
    cor_long[mouse_model == mid],
    human_cell_type ~ mouse_cell_type,
    value.var = "spearman_rho"
  )
  fwrite(mat_dt, file.path(TABLE_DIR, paste0("humanIBD_vs_", sanitize_filename(mid), "_spearman_matrix.csv")))
}

fwrite(cor_long, file.path(TABLE_DIR, "all_humanIBD_vs_mouse_spearman_long.csv"))
fwrite(matched_cor, file.path(TABLE_DIR, "matched_celltype_correlations.csv"))
fwrite(self_rank, file.path(TABLE_DIR, "self_match_ranks.csv"))
fwrite(model_summary, file.path(TABLE_DIR, "model_level_correlation_summary.csv"))

message("Step 3 complete.")
