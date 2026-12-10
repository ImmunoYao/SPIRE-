source(file.path(Sys.getenv("SPIRE_IBD_CODE_DIR", unset="ibd"), "IBD_00_config.R"))

z_profiles <- read_required(file.path(TABLE_DIR, "zscore_model_profiles_wide.csv"))
pathways <- read_required(file.path(TABLE_DIR, "shared_hallmark_pathways.csv"))$pathway
matched_sig <- read_required(file.path(TABLE_DIR, "matched_celltype_significance.csv"))

human <- z_profiles[model_id == REFERENCE_MODEL]
mouse <- z_profiles[model_id %in% MOUSE_MODELS]
driver <- rbindlist(lapply(MOUSE_MODELS, function(mid) {
  rbindlist(lapply(TARGET_CELLTYPES, function(ct) {
    hrow <- human[cell_type == ct]
    mrow <- mouse[model_id == mid & cell_type == ct]
    if (nrow(hrow) == 0L || nrow(mrow) == 0L) return(NULL)
    data.table(mouse_model = mid, cell_type = ct, pathway = pathways, human_z = as.numeric(hrow[, ..pathways]), mouse_z = as.numeric(mrow[, ..pathways]))
  }))
}), use.names = TRUE)

driver[, product_contribution := human_z * mouse_z]
driver[, abs_difference := abs(human_z - mouse_z)]
driver[, direction_class := fifelse(human_z > 0 & mouse_z > 0, "Concordantly UP", fifelse(human_z < 0 & mouse_z < 0, "Concordantly DOWN", "Discordant"))]
driver[, concordant := direction_class != "Discordant"]
driver <- merge(driver, matched_sig[, .(mouse_model, cell_type = human_cell_type, observed_spearman_rho, p_value_two_sided, q_value_BH_within_model)], by = c("mouse_model", "cell_type"), all.x = TRUE, sort = FALSE)

summary <- driver[, .(
  n_pathways = .N,
  n_concordant = sum(concordant, na.rm = TRUE),
  n_discordant = sum(!concordant, na.rm = TRUE),
  concordant_fraction = mean(concordant, na.rm = TRUE),
  mean_product_contribution = mean(product_contribution, na.rm = TRUE),
  mean_abs_difference = mean(abs_difference, na.rm = TRUE)
), by = .(mouse_model, cell_type)]

model_summary <- summary[, .(
  mean_pathway_concordant_fraction = mean(concordant_fraction, na.rm = TRUE),
  mean_pathway_product_contribution = mean(mean_product_contribution, na.rm = TRUE),
  mean_pathway_abs_difference = mean(mean_abs_difference, na.rm = TRUE),
  mean_discordant_pathway_count = mean(n_discordant, na.rm = TRUE),
  total_discordant_pathway_count = sum(n_discordant, na.rm = TRUE)
), by = mouse_model]

fwrite(driver, file.path(TABLE_DIR, "pathway_driver_all_pairs.csv"))
fwrite(summary, file.path(TABLE_DIR, "pathway_concordance_summary.csv"))
fwrite(model_summary, file.path(TABLE_DIR, "model_pathway_summary.csv"))
fwrite(driver[direction_class == "Concordantly UP"][order(-product_contribution)], file.path(TABLE_DIR, "top_concordant_up_pathways.csv"))
fwrite(driver[direction_class == "Concordantly DOWN"][order(-product_contribution)], file.path(TABLE_DIR, "top_concordant_down_pathways.csv"))
fwrite(driver[direction_class == "Discordant"][order(product_contribution)], file.path(TABLE_DIR, "top_discordant_pathways.csv"))

message("Step 6 complete.")
