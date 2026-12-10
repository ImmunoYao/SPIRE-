source(file.path(Sys.getenv("SPIRE_IBD_CODE_DIR", unset="ibd"), "IBD_00_config.R"))

cor_long <- read_required(file.path(TABLE_DIR, "all_humanIBD_vs_mouse_spearman_long.csv"))
matched_sig <- read_required(file.path(TABLE_DIR, "matched_celltype_significance.csv"))
self_rank <- read_required(file.path(TABLE_DIR, "self_match_ranks.csv"))

cor_long[, mouse_model := factor(mouse_model, levels = MOUSE_MODELS)]
cor_long[, human_cell_type := factor(human_cell_type, levels = rev(TARGET_CELLTYPES))]
cor_long[, mouse_cell_type := factor(mouse_cell_type, levels = TARGET_CELLTYPES)]
cor_long[, rho_label := ifelse(is.finite(spearman_rho), sprintf("%.2f", spearman_rho), "")]
cor_long[, rho_text_color := ifelse(is.finite(spearman_rho) & abs(spearman_rho) >= 0.55, "white", "black")]

fig_heatmap <- ggplot(cor_long, aes(x = mouse_cell_type, y = human_cell_type, fill = spearman_rho)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_tile(data = cor_long[matched_cell_type == TRUE], aes(x = mouse_cell_type, y = human_cell_type), fill = NA, color = "black", linewidth = 0.45) +
  geom_text(aes(label = rho_label, color = rho_text_color), size = 2.4, show.legend = FALSE, na.rm = TRUE) +
  facet_wrap(~ mouse_model, scales = "free_x") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), na.value = "grey85", name = "Spearman rho", guide = guide_colourbar(raster = FALSE)) +
  scale_color_identity() +
  labs(title = "Human IBD vs mouse IBD model cell-type correlation", x = "Mouse model cell type", y = "Human IBD cell type") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), strip.background = element_rect(fill = "grey92", color = "grey60"), plot.title = element_text(hjust = 0))
save_vector_pdf(fig_heatmap, "IBD_FigureX_C_correlation_heatmaps", width = 12, height = 8)

matched_plot <- matched_sig[human_cell_type == mouse_cell_type]
matched_plot[, q_label := sig_label(q_value_BH_within_model)]
matched_plot[, abs_rho := abs(observed_spearman_rho)]
matched_plot[, mouse_model := factor(mouse_model, levels = MOUSE_MODELS)]
matched_plot[, human_cell_type := factor(human_cell_type, levels = rev(TARGET_CELLTYPES))]
fig_dot <- ggplot(matched_plot, aes(x = mouse_model, y = human_cell_type)) +
  geom_point(aes(size = abs_rho, color = observed_spearman_rho), na.rm = TRUE) +
  geom_text(aes(label = q_label), nudge_x = 0.25, size = 4, na.rm = TRUE) +
  scale_color_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), name = "Matched rho", guide = guide_colourbar(raster = FALSE)) +
  scale_size_continuous(range = c(2, 7), name = "|Matched rho|") +
  labs(title = "Matched cell-type correlations", subtitle = "* q<=0.05, ** q<=0.01, *** q<=0.001; BH adjusted within each model", x = "Mouse model", y = "Cell type") +
  theme_bw(base_size = 10) +
  theme(panel.grid.major = element_line(color = "grey90", linewidth = 0.25), panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(hjust = 0))
save_vector_pdf(fig_dot, "IBD_FigureX_D_matched_celltype_dotplot", width = 8, height = 6)

self_rank[, mouse_model := factor(mouse_model, levels = MOUSE_MODELS)]
self_rank[, human_cell_type := factor(human_cell_type, levels = rev(TARGET_CELLTYPES))]
fig_rank <- ggplot(self_rank, aes(x = mouse_model, y = human_cell_type, fill = self_rank)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(is.na(self_rank), "NA", as.character(self_rank))), size = 3) +
  scale_fill_gradient(low = "#B2182B", high = "#FEE8C8", na.value = "grey85", name = "Self-match rank", guide = guide_colourbar(raster = FALSE)) +
  labs(title = "Self-match rank of each human IBD cell type", x = "Mouse model", y = "Human IBD cell type") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(hjust = 0))
save_vector_pdf(fig_rank, "IBD_FigureX_E_self_match_rank_heatmap", width = 7.5, height = 6)

message("Step 5 complete.")
