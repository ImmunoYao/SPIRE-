source(file.path(Sys.getenv("SPIRE_IBD_CODE_DIR", unset="ibd"), "IBD_00_config.R"))

matched_cor <- read_required(file.path(TABLE_DIR, "matched_celltype_correlations.csv"))
self_rank <- read_required(file.path(TABLE_DIR, "self_match_ranks.csv"))
model_cor_summary <- read_required(file.path(TABLE_DIR, "model_level_correlation_summary.csv"))
matched_sig <- read_required(file.path(TABLE_DIR, "matched_celltype_significance.csv"))
global_summary <- read_required(file.path(TABLE_DIR, "global_matched_vs_mismatched_permutation.csv"))
global_null <- read_required(file.path(TABLE_DIR, "global_null_distribution.csv"))
pathway_model_summary <- read_required(file.path(TABLE_DIR, "model_pathway_summary.csv"))
pathway_driver <- read_required(file.path(TABLE_DIR, "pathway_driver_all_pairs.csv"))
sensitivity_model <- read_required(file.path(TABLE_DIR, "sensitivity_model_summary.csv"))
leave_one <- read_required(file.path(TABLE_DIR, "sensitivity_leave_one_celltype_out_summary.csv"))
retention_model <- read_required(file.path(TABLE_DIR, "sensitivity_retention_model_summary.csv"))

final_matched_celltype_summary <- merge(
  CJ(mouse_model = MOUSE_MODELS, cell_type = TARGET_CELLTYPES, unique = TRUE),
  matched_cor,
  by = c("mouse_model", "cell_type"),
  all.x = TRUE,
  sort = FALSE
)
final_matched_celltype_summary <- merge(
  final_matched_celltype_summary,
  matched_sig[, .(mouse_model, cell_type = human_cell_type, observed_spearman_rho, p_value_two_sided, q_value_BH_within_model, q_value_BH_all_pairs)],
  by = c("mouse_model", "cell_type"),
  all.x = TRUE,
  sort = FALSE
)
final_matched_celltype_summary[, significance := sig_label(q_value_BH_within_model)]
final_matched_celltype_summary[, significant_q05 := !is.na(q_value_BH_within_model) & q_value_BH_within_model <= 0.05]

coverage_summary <- final_matched_celltype_summary[, .(
  n_target_celltypes = length(TARGET_CELLTYPES),
  n_available_matched_celltypes_from_final_table = sum(is.finite(matched_rho)),
  n_significant_matched_celltypes = sum(significant_q05, na.rm = TRUE)
), by = mouse_model]
self_rank_summary <- self_rank[, .(
  n_rank1_self_matches = sum(self_rank == 1L, na.rm = TRUE),
  mean_self_rho = mean(self_rho, na.rm = TRUE),
  median_self_rho = stats::median(self_rho, na.rm = TRUE)
), by = mouse_model]

final_model_summary <- Reduce(
  function(x, y) merge(x, y, by = "mouse_model", all = TRUE, sort = FALSE),
  list(coverage_summary, model_cor_summary, self_rank_summary, global_summary, pathway_model_summary, retention_model)
)
final_model_summary[, rank_mean_matched_rho := frank(-mean_matched_rho, ties.method = "min")]
final_model_summary[, rank_global_structure_p := frank(p_value_greater, ties.method = "min")]
final_model_summary[, rank_sensitivity_retention := frank(-mean_sensitivity_retention_ratio_capped, ties.method = "min")]
final_model_summary[, rank_discordant_pathway_count := frank(mean_discordant_pathway_count, ties.method = "min")]
final_model_summary[, model_order_index := match(mouse_model, MOUSE_MODELS)]
setorder(final_model_summary, model_order_index)

protocol_metric_raw <- final_model_summary[, .(
  mouse_model,
  mean_matched_rho = mean_matched_rho,
  rank1_self_match_fraction = n_rank1_self_matches / pmax(n_available_matched_celltypes, 1),
  global_structure_neg_log10_p = -log10(pmax(p_value_greater, .Machine$double.xmin)),
  sensitivity_retention_ratio = mean_sensitivity_retention_ratio_capped,
  discordant_pathway_count = mean_discordant_pathway_count
)]

protocol_metric_bounds <- data.table(
  metric = c(
    "mean_matched_rho",
    "rank1_self_match_fraction",
    "global_structure_neg_log10_p",
    "sensitivity_retention_ratio",
    "discordant_pathway_count"
  ),
  lower_bound = c(0, 0, 0, 0.75, 0),
  upper_bound = c(1, 1, 4, 1, 25),
  higher_is_better = c(TRUE, TRUE, TRUE, TRUE, FALSE),
  rationale = c(
    "Spearman rho is shown on a biologically interpretable 0 to 1 positive-similarity scale.",
    "Rank=1 fraction is a natural 0 to 1 fraction.",
    "-log10 global p is scaled from 0 to 4 so moderate significant support is not forced to an extreme.",
    "Sensitivity retention is scaled from 0.75 to 1 to distinguish robust classic models without collapsing them to zero.",
    "Discordant pathway burden is reverse-scaled from 0 to 25 discordant pathways."
  )
)

bounded_scale <- function(x, lower, upper, higher_is_better = TRUE) {
  y <- (x - lower) / (upper - lower)
  y <- pmax(0, pmin(1, y))
  if (!higher_is_better) y <- 1 - y
  y
}

protocol_metric_scaled <- copy(protocol_metric_raw)
protocol_metric_scaled[, mean_matched_rho := bounded_scale(mean_matched_rho, 0, 1, TRUE)]
protocol_metric_scaled[, rank1_self_match_fraction := bounded_scale(rank1_self_match_fraction, 0, 1, TRUE)]
protocol_metric_scaled[, global_structure_neg_log10_p := bounded_scale(global_structure_neg_log10_p, 0, 4, TRUE)]
protocol_metric_scaled[, sensitivity_retention_ratio := bounded_scale(sensitivity_retention_ratio, 0.75, 1, TRUE)]
protocol_metric_scaled[, discordant_pathway_count := bounded_scale(discordant_pathway_count, 0, 25, FALSE)]

metric_names <- c(
  "mean_matched_rho",
  "rank1_self_match_fraction",
  "global_structure_neg_log10_p",
  "sensitivity_retention_ratio",
  "discordant_pathway_count"
)
metric_labels <- c(
  mean_matched_rho = "Mean Spearman rho",
  rank1_self_match_fraction = "Rank=1 fraction",
  global_structure_neg_log10_p = "-log10 global p",
  sensitivity_retention_ratio = "Sensitivity retention",
  discordant_pathway_count = "Low discordance"
)
protocol_metric_long <- merge(
  melt(protocol_metric_scaled, id.vars = "mouse_model", measure.vars = metric_names, variable.name = "metric", value.name = "scaled_value"),
  melt(protocol_metric_raw, id.vars = "mouse_model", measure.vars = metric_names, variable.name = "metric", value.name = "raw_value"),
  by = c("mouse_model", "metric"),
  all = TRUE,
  sort = FALSE
)
protocol_metric_long[, metric_label := factor(metric_labels[metric], levels = rev(metric_labels[metric_names]))]
protocol_metric_long[, mouse_model := factor(mouse_model, levels = MOUSE_MODELS)]
protocol_metric_long[, raw_value_label := raw_label(metric, raw_value)]
protocol_metric_long[, label_x := pmin(1.02, scaled_value + 0.035)]
protocol_metric_long[, metric_order_index := match(metric, metric_names)]
setorder(protocol_metric_long, mouse_model, metric_order_index)

fwrite(final_model_summary, file.path(TABLE_DIR, "final_model_summary.csv"))
fwrite(final_matched_celltype_summary, file.path(TABLE_DIR, "final_matched_celltype_summary.csv"))
fwrite(protocol_metric_raw, file.path(TABLE_DIR, "protocol_dimension_table_raw.csv"))
fwrite(protocol_metric_scaled, file.path(TABLE_DIR, "protocol_dimension_table_scaled.csv"))
fwrite(protocol_metric_bounds, file.path(TABLE_DIR, "protocol_dimension_scaling_bounds.csv"))
fwrite(protocol_metric_long, file.path(TABLE_DIR, "protocol_dimension_radar_table.csv"))
fwrite(protocol_metric_long, file.path(TABLE_DIR, "protocol_dimension_radar_plot_input.csv"))

celltype_radar_table <- final_matched_celltype_summary[, .(mouse_model, cell_type, matched_rho)]
fig_cell_radar <- make_radar(
  dt = celltype_radar_table,
  model_col = "mouse_model",
  axis_col = "cell_type",
  value_col = "matched_rho",
  axis_levels = TARGET_CELLTYPES,
  model_levels = MOUSE_MODELS,
  model_colors = MODEL_COLORS,
  title = "IBD Figure Y-A. Matched cell-type Spearman rho",
  subtitle = "Axis values are original rho; radial mapping uses rho from -1 to 1",
  value_min = -1,
  value_max = 1,
  ring_labels = c("-1.00", "-0.50", "0", "0.50", "1.00")
)
save_vector_pdf(fig_cell_radar, "IBD_FigureY_A_celltype_matched_rho_radar", width = 8.2, height = 6.2)

fig_protocol_radar <- make_protocol_dimension_radar(
  dt = protocol_metric_long,
  model_levels = MOUSE_MODELS,
  model_colors = MODEL_COLORS,
  title = "IBD Figure Y-B. Protocol-dimension radar",
  subtitle = "Axes use fixed protocol bounds; raw values and bounds are exported in companion tables"
)
unlink(file.path(FIG_DIR, "IBD_FigureY_B_protocol_dimension_radar.pdf"))
save_vector_pdf(fig_protocol_radar, "IBD_FigureY_B_protocol_dimension_radar", width = 8.2, height = 6.2)

fig_protocol_dot <- ggplot(protocol_metric_long, aes(x = scaled_value, y = metric_label, color = mouse_model)) +
  geom_vline(xintercept = c(0, 0.5, 1), color = "grey88", linewidth = 0.35) +
  geom_line(aes(group = metric_label), color = "grey82", linewidth = 0.3) +
  geom_point(size = 3, na.rm = TRUE) +
  geom_text(aes(x = label_x, label = raw_value_label), size = 2.8, hjust = 0, show.legend = FALSE, na.rm = TRUE) +
  facet_wrap(~ mouse_model, nrow = 1) +
  scale_color_manual(values = MODEL_COLORS, drop = FALSE) +
  scale_x_continuous(limits = c(0, 1.18), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(title = "IBD Figure Y-B. Protocol-dimension dot plot", subtitle = "Point position is min-max scaled within each dimension; labels show raw values", x = "Scaled score within dimension", y = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92", color = "grey65"), axis.text.y = element_text(color = "grey20"), plot.title = element_text(hjust = 0))
save_vector_pdf(fig_protocol_dot, "IBD_FigureY_B_protocol_dimension_dotplot", width = 11.5, height = 4.8)

single_radars <- lapply(MOUSE_MODELS, function(model_name) {
  make_single_protocol_radar(protocol_metric_long, model_name, MODEL_COLORS[[model_name]])
})
names(single_radars) <- MOUSE_MODELS
single_radar_files <- character()
for (model_name in MOUSE_MODELS) {
  out_name <- paste0("IBD_FigureY_B_protocol_dimension_radar_", sanitize_filename(model_name))
  save_vector_pdf(single_radars[[model_name]], out_name, width = 6.4, height = 4.6)
  single_radar_files <- c(single_radar_files, file.path(FIG_DIR, paste0(out_name, ".pdf")))
}
grDevices::pdf(
  file.path(FIG_DIR, "IBD_FigureY_B_protocol_dimension_individual_radars.pdf"),
  width = 12.8,
  height = 9.2,
  onefile = TRUE,
  useDingbats = FALSE,
  colormodel = "rgb",
  bg = "white"
)
grid::grid.newpage()
single_layout <- grid::grid.layout(nrow = 2, ncol = 2)
grid::pushViewport(grid::viewport(layout = single_layout))
for (i in seq_along(MOUSE_MODELS)) {
  print(single_radars[[MOUSE_MODELS[i]]], vp = grid::viewport(layout.pos.row = ceiling(i / 2), layout.pos.col = ifelse(i %% 2 == 1, 1, 2)))
}
grid::popViewport()
grDevices::dev.off()

global_plot_dt <- merge(global_null, global_summary[, .(mouse_model, observed_matched_minus_mismatched, p_value_greater)], by = "mouse_model", all.x = TRUE, sort = FALSE)
global_plot_dt[, mouse_model := factor(mouse_model, levels = MOUSE_MODELS)]
fig_global <- ggplot(global_plot_dt, aes(x = null_matched_minus_mismatched)) +
  geom_histogram(bins = 45, fill = "grey78", color = "white", linewidth = 0.15) +
  geom_vline(aes(xintercept = observed_matched_minus_mismatched, color = mouse_model), linewidth = 0.85) +
  facet_wrap(~ mouse_model, nrow = 2, scales = "free_y") +
  scale_color_manual(values = MODEL_COLORS, drop = FALSE) +
  labs(title = "IBD Figure Y-C. Global cell-label permutation null distributions", x = "Null matched-minus-mismatched statistic", y = "Permutation count") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92", color = "grey65"), plot.title = element_text(hjust = 0))
save_vector_pdf(fig_global, "IBD_FigureY_C_global_permutation_null_distributions", width = 8.5, height = 6.5)

sensitivity_heatmap <- rbind(
  sensitivity_model[, .(mouse_model, analysis_name, mean_matched_rho)],
  leave_one[, .(mouse_model, analysis_name, mean_matched_rho)],
  use.names = TRUE
)
sensitivity_heatmap[, analysis_name := factor(analysis_name, levels = c("full_50_pathways", "without_broad_pathways", paste0("leave_out_", TARGET_CELLTYPES)))]
sensitivity_heatmap[, mouse_model := factor(mouse_model, levels = rev(MOUSE_MODELS))]
sensitivity_heatmap[, value_label := ifelse(is.finite(mean_matched_rho), sprintf("%.2f", mean_matched_rho), "NA")]
fig_sens <- ggplot(sensitivity_heatmap, aes(x = analysis_name, y = mouse_model, fill = mean_matched_rho)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = value_label), size = 2.8) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), na.value = "grey85", name = "Mean matched rho", guide = guide_colourbar(raster = FALSE)) +
  labs(title = "IBD Figure Y-D. Sensitivity analysis", x = NULL, y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), plot.title = element_text(hjust = 0))
save_vector_pdf(fig_sens, "IBD_FigureY_D_sensitivity_analysis_heatmap", width = 8.8, height = 4.8)

top_pathways <- pathway_driver[
  direction_class %in% c("Concordantly UP", "Concordantly DOWN", "Discordant"),
  .(mean_abs_product_contribution = mean(abs(product_contribution), na.rm = TRUE)),
  by = .(direction_class, pathway)
][order(direction_class, -mean_abs_product_contribution), head(.SD, 8), by = direction_class]
pathway_heatmap <- merge(pathway_driver, top_pathways[, .(direction_class, pathway)], by = c("direction_class", "pathway"), all = FALSE, sort = FALSE)
pathway_heatmap[, model_celltype := paste(mouse_model, cell_type, sep = " | ")]
pathway_heatmap <- pathway_heatmap[, .(product_contribution = mean(product_contribution, na.rm = TRUE)), by = .(direction_class, pathway, mouse_model, cell_type, model_celltype)]
pathway_order <- top_pathways[order(match(direction_class, c("Concordantly UP", "Concordantly DOWN", "Discordant")), -mean_abs_product_contribution), paste(direction_class, pathway, sep = " :: ")]
pathway_heatmap[, pathway_panel_label := factor(paste(direction_class, pathway, sep = " :: "), levels = rev(pathway_order))]
pathway_heatmap[, model_celltype := factor(model_celltype, levels = as.vector(outer(MOUSE_MODELS, TARGET_CELLTYPES, paste, sep = " | ")))]
fig_path <- ggplot(pathway_heatmap, aes(x = model_celltype, y = pathway_panel_label, fill = product_contribution)) +
  geom_tile(color = "white", linewidth = 0.18) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, na.value = "grey85", name = "Product contribution", guide = guide_colourbar(raster = FALSE)) +
  labs(title = "IBD Figure Y-E. Pathway concordance and discordance drivers", x = "Model | cell type", y = NULL) +
  theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1), axis.text.y = element_text(size = 7), plot.title = element_text(hjust = 0))
save_vector_pdf(fig_path, "IBD_FigureY_E_pathway_concordance_discordance_heatmap", width = 12.5, height = 8.5)
fwrite(pathway_heatmap, file.path(TABLE_DIR, "figure_y_pathway_heatmap_table.csv"))

panel_manifest <- data.table(
  panel = c("Y-A", "Y-B radar", "Y-B dotplot", "Y-B individual radars", paste0("Y-B individual radar: ", MOUSE_MODELS), "Y-C", "Y-D", "Y-E"),
  file = file.path(FIG_DIR, c(
    "IBD_FigureY_A_celltype_matched_rho_radar.pdf",
    "IBD_FigureY_B_protocol_dimension_radar.pdf",
    "IBD_FigureY_B_protocol_dimension_dotplot.pdf",
    "IBD_FigureY_B_protocol_dimension_individual_radars.pdf",
    basename(single_radar_files),
    "IBD_FigureY_C_global_permutation_null_distributions.pdf",
    "IBD_FigureY_D_sensitivity_analysis_heatmap.pdf",
    "IBD_FigureY_E_pathway_concordance_discordance_heatmap.pdf"
  ))
)
panel_manifest[, file_exists := file.exists(file)]
fwrite(panel_manifest, file.path(TABLE_DIR, "figure_y_panel_manifest.csv"))

saveRDS(
  list(
    final_model_summary = final_model_summary,
    final_matched_celltype_summary = final_matched_celltype_summary,
    protocol_metric_raw = protocol_metric_raw,
    protocol_metric_scaled = protocol_metric_scaled,
    protocol_metric_long = protocol_metric_long
  ),
  file.path(OUT_DIR, "ibd_step8_final_summary_and_figure_y_results.rds")
)

message("Step 8 complete.")
