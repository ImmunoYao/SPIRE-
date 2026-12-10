source(file.path(Sys.getenv("SPIRE_IBD_CODE_DIR", unset="ibd"), "IBD_00_config.R"))

model_profiles <- read_required(file.path(TABLE_DIR, "model_equal_sample_mean_AUCell.csv"))
pathways <- read_required(file.path(TABLE_DIR, "shared_hallmark_pathways.csv"))$pathway

broad <- unique(unlist(lapply(BROAD_PATHWAY_PATTERNS, function(p) grep(p, pathways, value = TRUE))))
analyses <- list(full_50_pathways = pathways, without_broad_pathways = setdiff(pathways, broad))

sensitivity_model <- rbindlist(lapply(names(analyses), function(aname) {
  z <- scale_pathways_by_model(model_profiles, analyses[[aname]])
  cor_long <- make_correlation_long(z, analyses[[aname]])
  s <- summarize_correlations(cor_long)$model_summary
  s[, analysis_name := aname]
  s
}), use.names = TRUE, fill = TRUE)

leave_one <- rbindlist(lapply(TARGET_CELLTYPES, function(left_out) {
  keep_ct <- setdiff(TARGET_CELLTYPES, left_out)
  z <- scale_pathways_by_model(model_profiles[cell_type %in% keep_ct], pathways)
  cor_long <- make_correlation_long(z, pathways, target_celltypes = keep_ct)
  s <- summarize_correlations(cor_long)$model_summary
  s[, analysis_name := paste0("leave_out_", left_out)]
  s[, left_out_cell_type := left_out]
  s
}), use.names = TRUE, fill = TRUE)

combined <- rbind(
  sensitivity_model[, .(mouse_model, analysis_name, mean_matched_rho)],
  leave_one[, .(mouse_model, analysis_name, mean_matched_rho)],
  use.names = TRUE
)
full_ref <- combined[analysis_name == "full_50_pathways", .(mouse_model, full_50_mean_matched_rho = mean_matched_rho)]
retention <- merge(combined[analysis_name != "full_50_pathways"], full_ref, by = "mouse_model", all.x = TRUE, sort = FALSE)
retention[, retention_ratio := mean_matched_rho / full_50_mean_matched_rho]
retention[, retention_ratio_capped := pmin(retention_ratio, 1)]
retention_model <- retention[, .(
  n_sensitivity_checks = .N,
  mean_sensitivity_retention_ratio = mean(retention_ratio, na.rm = TRUE),
  mean_sensitivity_retention_ratio_capped = mean(retention_ratio_capped, na.rm = TRUE)
), by = mouse_model]

fwrite(sensitivity_model, file.path(TABLE_DIR, "sensitivity_model_summary.csv"))
fwrite(leave_one, file.path(TABLE_DIR, "sensitivity_leave_one_celltype_out_summary.csv"))
fwrite(retention, file.path(TABLE_DIR, "sensitivity_retention_summary.csv"))
fwrite(retention_model, file.path(TABLE_DIR, "sensitivity_retention_model_summary.csv"))

message("Step 7 complete.")
