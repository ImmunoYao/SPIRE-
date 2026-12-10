source(file.path(Sys.getenv("SPIRE_IBD_CODE_DIR", unset="ibd"), "IBD_00_config.R"))

z_profiles <- read_required(file.path(TABLE_DIR, "zscore_model_profiles_wide.csv"))
pathways <- read_required(file.path(TABLE_DIR, "shared_hallmark_pathways.csv"))$pathway
cor_long <- read_required(file.path(TABLE_DIR, "all_humanIBD_vs_mouse_spearman_long.csv"))

set.seed(PERMUTATION_SEED)
human <- z_profiles[model_id == REFERENCE_MODEL]
mouse <- z_profiles[model_id %in% MOUSE_MODELS]
pairs <- CJ(mouse_model = MOUSE_MODELS, human_cell_type = TARGET_CELLTYPES, mouse_cell_type = TARGET_CELLTYPES, unique = TRUE)

pairwise_perm <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  mid <- pairs$mouse_model[i]
  hct <- pairs$human_cell_type[i]
  mct <- pairs$mouse_cell_type[i]
  hv <- as.numeric(human[cell_type == hct, ..pathways])
  mv <- as.numeric(mouse[model_id == mid & cell_type == mct, ..pathways])
  obs <- spearman_pair(hv, mv)
  if (!is.finite(obs)) {
    return(data.table(mouse_model = mid, human_cell_type = hct, mouse_cell_type = mct, observed_spearman_rho = NA_real_, p_value_two_sided = NA_real_, p_value_greater = NA_real_))
  }
  null <- replicate(N_PAIRWISE_PERMUTATIONS, spearman_pair(hv, sample(mv)))
  data.table(
    mouse_model = mid,
    human_cell_type = hct,
    mouse_cell_type = mct,
    observed_spearman_rho = obs,
    p_value_two_sided = (sum(abs(null) >= abs(obs), na.rm = TRUE) + 1) / (sum(is.finite(null)) + 1),
    p_value_greater = (sum(null >= obs, na.rm = TRUE) + 1) / (sum(is.finite(null)) + 1)
  )
}))
pairwise_perm[, q_value_BH_all_pairs := stats::p.adjust(p_value_two_sided, method = "BH")]
pairwise_perm[, q_value_BH_within_model := stats::p.adjust(p_value_two_sided, method = "BH"), by = mouse_model]
matched_sig <- pairwise_perm[human_cell_type == mouse_cell_type]

set.seed(PERMUTATION_SEED + 1L)
global_null <- rbindlist(lapply(MOUSE_MODELS, function(mid) {
  d <- cor_long[mouse_model == mid & is.finite(spearman_rho)]
  rbindlist(lapply(seq_len(N_GLOBAL_PERMUTATIONS), function(iter) {
    map <- data.table(mouse_cell_type = TARGET_CELLTYPES, shuffled_mouse_cell_type = sample(TARGET_CELLTYPES))
    x <- merge(d, map, by = "mouse_cell_type", all.x = TRUE, sort = FALSE)
    x[, shuffled_matched := human_cell_type == shuffled_mouse_cell_type]
    data.table(
      mouse_model = mid,
      iteration = iter,
      null_matched_minus_mismatched = mean(x[shuffled_matched == TRUE, spearman_rho], na.rm = TRUE) - mean(x[shuffled_matched == FALSE, spearman_rho], na.rm = TRUE)
    )
  }))
}))

observed_global <- cor_long[, .(
  observed_matched_minus_mismatched = mean(spearman_rho[matched_cell_type == TRUE & is.finite(spearman_rho)], na.rm = TRUE) -
    mean(spearman_rho[matched_cell_type == FALSE & is.finite(spearman_rho)], na.rm = TRUE)
), by = mouse_model]

global_summary <- merge(
  observed_global,
  global_null[, .(
    p_value_greater = (sum(null_matched_minus_mismatched >= observed_global[mouse_model == .BY$mouse_model, observed_matched_minus_mismatched], na.rm = TRUE) + 1) / (.N + 1),
    p_value_two_sided = (sum(abs(null_matched_minus_mismatched) >= abs(observed_global[mouse_model == .BY$mouse_model, observed_matched_minus_mismatched]), na.rm = TRUE) + 1) / (.N + 1)
  ), by = mouse_model],
  by = "mouse_model",
  all.x = TRUE,
  sort = FALSE
)
global_summary[, q_value_BH_greater := stats::p.adjust(p_value_greater, method = "BH")]
global_summary[, q_value_BH_two_sided := stats::p.adjust(p_value_two_sided, method = "BH")]

fwrite(pairwise_perm, file.path(TABLE_DIR, "pairwise_pathway_permutation_results.csv"))
fwrite(matched_sig, file.path(TABLE_DIR, "matched_celltype_significance.csv"))
fwrite(global_summary, file.path(TABLE_DIR, "global_matched_vs_mismatched_permutation.csv"))
fwrite(global_null, file.path(TABLE_DIR, "global_null_distribution.csv"))

message("Step 4 complete.")
