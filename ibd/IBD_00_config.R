options(stringsAsFactors = FALSE)

required_pkgs <- c("data.table", "ggplot2")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop(
    "Missing R package(s): ", paste(missing_pkgs, collapse = ", "),
    "\nInstall first in RStudio: install.packages(c('data.table', 'ggplot2'))",
    call. = FALSE
  )
}

library(data.table)
library(ggplot2)

IBD_DIR <- Sys.getenv("SPIRE_IBD_DIR", unset="")
if (!nzchar(IBD_DIR)) stop("Set SPIRE_IBD_DIR to a writable analysis directory")
OUT_DIR <- file.path(IBD_DIR, "IBD_SPIRE_outputs")
TABLE_DIR <- file.path(OUT_DIR, "tables")
FIG_DIR <- file.path(OUT_DIR, "figures")
QC_DIR <- file.path(OUT_DIR, "qc")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(QC_DIR, recursive = TRUE, showWarnings = FALSE)

HUMAN_FILE <- file.path(IBD_DIR, "GSE134809_involved_hallmark50_AUCell_scores_by_cell.csv")
DSS_IL10_FILE <- file.path(IBD_DIR, "GSE193342_selected_samples_noNA_hallmark_AUCell_scores_by_cell.csv")
TNFDARE_FILE <- file.path(IBD_DIR, "GSE255350_TNFDARE_hallmark_AUCell_scores_by_cell.csv")

REFERENCE_MODEL <- "Human_IBD"
MOUSE_MODELS <- c("Acute_DSS_IBD", "Chronic_DSS_IBD", "IL10_KO_spontaneous_IBD", "TNFDARE_spontaneous_IBD")
MODEL_ORDER <- c(REFERENCE_MODEL, MOUSE_MODELS)
TARGET_CELLTYPES <- c("T cell", "B cell", "Macrophage", "DC", "Fibroblast")

MODEL_COLORS <- c(
  "Acute_DSS_IBD" = "#B2182B",
  "Chronic_DSS_IBD" = "#2166AC",
  "IL10_KO_spontaneous_IBD" = "#1B7837",
  "TNFDARE_spontaneous_IBD" = "#762A83"
)

PERMUTATION_SEED <- 20260706L
N_PAIRWISE_PERMUTATIONS <- 1000L
N_GLOBAL_PERMUTATIONS <- 10000L

BROAD_PATHWAY_PATTERNS <- c(
  "E2F_TARGETS", "G2M_CHECKPOINT", "MYC_TARGETS", "MITOTIC_SPINDLE",
  "OXIDATIVE_PHOSPHORYLATION", "GLYCOLYSIS", "FATTY_ACID_METABOLISM",
  "CHOLESTEROL_HOMEOSTASIS", "PEROXISOME", "DNA_REPAIR"
)

read_required <- function(path) {
  if (!file.exists(path)) stop("Cannot find required file:\n", path, call. = FALSE)
  fread(path, showProgress = TRUE)
}

save_vector_pdf <- function(plot, filename, width, height) {
  grDevices::pdf(
    file = file.path(FIG_DIR, paste0(filename, ".pdf")),
    width = width,
    height = height,
    onefile = TRUE,
    useDingbats = FALSE,
    colormodel = "rgb",
    bg = "white"
  )
  print(plot)
  grDevices::dev.off()
}

sanitize_filename <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)

canonical_cell_type <- function(x) {
  z <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(z))
  out[grepl("\\bt\\s*cell\\b|\\btcell\\b|\\bt_cell\\b|\\bt-cell\\b|(^|[^a-z])t([^a-z]|$)|\\bcd4\\b|\\bcd8\\b", z)] <- "T cell"
  out[grepl("\\bb\\s*cell\\b|\\bbcell\\b|\\bb_cell\\b|\\bb-cell\\b|(^|[^a-z])b([^a-z]|$)|\\bplasma\\b", z)] <- "B cell"
  out[grepl("macrophage|macro|monocyte|myeloid", z)] <- "Macrophage"
  out[grepl("dendritic|\\bdc\\b|c dendritic", z)] <- "DC"
  out[grepl("fibroblast|fibro|stromal|mesenchymal", z)] <- "Fibroblast"
  out
}

spearman_pair <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L) return(NA_real_)
  suppressWarnings(stats::cor(x[ok], y[ok], method = "spearman"))
}

scale_pathways_by_model <- function(dt, pathways) {
  out <- copy(dt)
  for (mid in unique(out$model_id)) {
    idx <- which(out$model_id == mid)
    for (p in pathways) {
      x <- out[[p]][idx]
      ok <- is.finite(x)
      if (sum(ok) < 2L || stats::sd(x[ok], na.rm = TRUE) == 0) {
        out[[p]][idx] <- fifelse(ok, 0, NA_real_)
      } else {
        out[[p]][idx] <- as.numeric(scale(x))
      }
    }
  }
  out
}

sig_label <- function(q) {
  fifelse(is.na(q), "", fifelse(q <= 0.001, "***", fifelse(q <= 0.01, "**", fifelse(q <= 0.05, "*", ""))))
}

minmax_scale <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  rng <- range(x, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2]) || rng[1] == rng[2]) return(rep(0.5, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

minmax_scale_reverse <- function(x) {
  y <- minmax_scale(x)
  ifelse(is.na(y), NA_real_, 1 - y)
}

raw_label <- function(metric, value) {
  ifelse(
    is.na(value), "NA",
    ifelse(
      metric %in% c("mean_matched_rho", "sensitivity_retention_ratio"),
      sprintf("%.3f", value),
      ifelse(metric == "rank1_self_match_fraction", sprintf("%.2f", value),
        ifelse(metric == "global_structure_neg_log10_p", sprintf("%.2f", value), sprintf("%.1f", value))
      )
    )
  )
}

make_correlation_long <- function(z_profiles, pathways, target_celltypes = TARGET_CELLTYPES) {
  human <- z_profiles[model_id == REFERENCE_MODEL & cell_type %in% target_celltypes]
  mouse <- z_profiles[model_id %in% MOUSE_MODELS & cell_type %in% target_celltypes]
  out <- rbindlist(lapply(MOUSE_MODELS, function(mid) {
    md <- mouse[model_id == mid]
    rbindlist(lapply(target_celltypes, function(hct) {
      hv <- as.numeric(human[cell_type == hct, ..pathways])
      rbindlist(lapply(target_celltypes, function(mct) {
        mv <- as.numeric(md[cell_type == mct, ..pathways])
        data.table(
          mouse_model = mid,
          human_cell_type = hct,
          mouse_cell_type = mct,
          spearman_rho = spearman_pair(hv, mv),
          n_pathways_used = sum(is.finite(hv) & is.finite(mv))
        )
      }))
    }))
  }), use.names = TRUE)
  out[, matched_cell_type := human_cell_type == mouse_cell_type]
  out
}

summarize_correlations <- function(cor_long) {
  matched <- cor_long[matched_cell_type == TRUE, .(
    mouse_model,
    cell_type = human_cell_type,
    matched_rho = spearman_rho,
    n_pathways_used
  )]
  model_summary <- cor_long[, {
    matched_vals <- spearman_rho[matched_cell_type == TRUE & is.finite(spearman_rho)]
    mismatched_vals <- spearman_rho[matched_cell_type == FALSE & is.finite(spearman_rho)]
    data.table(
      n_available_matched_celltypes = length(matched_vals),
      mean_matched_rho = mean(matched_vals, na.rm = TRUE),
      median_matched_rho = stats::median(matched_vals, na.rm = TRUE),
      mean_mismatched_rho = mean(mismatched_vals, na.rm = TRUE),
      matched_minus_mismatched = mean(matched_vals, na.rm = TRUE) - mean(mismatched_vals, na.rm = TRUE)
    )
  }, by = mouse_model]
  self_rank <- cor_long[, {
    vals <- spearman_rho
    names(vals) <- mouse_cell_type
    finite_vals <- vals[is.finite(vals)]
    self_val <- vals[human_cell_type[1]]
    if (length(finite_vals) == 0L || length(self_val) == 0L || !is.finite(self_val)) {
      data.table(self_match_available = FALSE, self_rho = NA_real_, self_rank = NA_integer_)
    } else {
      data.table(
        self_match_available = TRUE,
        self_rho = as.numeric(self_val),
        self_rank = as.integer(rank(-finite_vals, ties.method = "min")[human_cell_type[1]])
      )
    }
  }, by = .(mouse_model, human_cell_type)]
  list(matched = matched, model_summary = model_summary, self_rank = self_rank)
}

make_radar <- function(dt, model_col, axis_col, value_col, axis_levels, model_levels, model_colors,
                       title, subtitle, value_min = 0, value_max = 1,
                       ring_labels = c("0", "0.25", "0.50", "0.75", "1.00")) {
  d <- copy(dt)
  setnames(d, c(model_col, axis_col, value_col), c("model_id_plot", "axis_id_plot", "value_plot"))
  d[, model_id_plot := factor(as.character(model_id_plot), levels = model_levels)]
  d[, axis_id_plot := factor(as.character(axis_id_plot), levels = axis_levels)]
  axis_meta <- data.table(axis_id_plot = factor(axis_levels, levels = axis_levels), axis_index = seq_along(axis_levels))
  axis_meta[, angle := pi / 2 - 2 * pi * (axis_index - 1) / length(axis_levels)]
  axis_meta[, x_end := cos(angle)]
  axis_meta[, y_end := sin(angle)]
  axis_meta[, x_label := 1.20 * cos(angle)]
  axis_meta[, y_label := 1.20 * sin(angle)]
  axis_meta[, hjust := fifelse(x_label > 0.1, 0, fifelse(x_label < -0.1, 1, 0.5))]
  axis_meta[, vjust := fifelse(y_label > 0.1, 0, fifelse(y_label < -0.1, 1, 0.5))]
  d <- merge(d, axis_meta[, .(axis_id_plot, axis_index, angle)], by = "axis_id_plot", all.x = TRUE, sort = FALSE)
  d[, radius := (value_plot - value_min) / (value_max - value_min)]
  d[!is.finite(radius), radius := NA_real_]
  d[, radius := pmax(0, pmin(1, radius))]
  d[, x := radius * cos(angle)]
  d[, y := radius * sin(angle)]
  setorder(d, model_id_plot, axis_index)
  closed <- d[is.finite(x) & is.finite(y), if (.N < 3L) .SD else rbind(.SD, .SD[1]), by = model_id_plot]
  grid <- rbindlist(lapply(c(0.25, 0.5, 0.75, 1), function(r) {
    theta <- seq(0, 2 * pi, length.out = 241)
    data.table(ring = r, x = r * cos(theta), y = r * sin(theta))
  }))
  ring_label_dt <- data.table(ring = c(0.25, 0.5, 0.75, 1), label = ring_labels[-1], x = 0.04, y = c(0.25, 0.5, 0.75, 1))
  ggplot() +
    geom_path(data = grid, aes(x = x, y = y, group = ring), color = "grey84", linewidth = 0.3) +
    geom_segment(data = axis_meta, aes(x = 0, y = 0, xend = x_end, yend = y_end), color = "grey84", linewidth = 0.3) +
    geom_text(data = axis_meta, aes(x = x_label, y = y_label, label = axis_id_plot, hjust = hjust, vjust = vjust), size = 3.2, color = "grey25") +
    geom_text(data = ring_label_dt, aes(x = x, y = y, label = label), size = 2.4, color = "grey45", hjust = 0) +
    geom_polygon(data = closed, aes(x = x, y = y, group = model_id_plot, color = model_id_plot, fill = model_id_plot), alpha = 0.09, linewidth = 0.75, na.rm = TRUE) +
    geom_path(data = closed, aes(x = x, y = y, group = model_id_plot, color = model_id_plot), linewidth = 0.9, na.rm = TRUE) +
    geom_point(data = d, aes(x = x, y = y, color = model_id_plot), size = 2.1, na.rm = TRUE) +
    coord_equal(xlim = c(-1.45, 1.55), ylim = c(-1.35, 1.35), clip = "off") +
    scale_color_manual(values = model_colors, drop = FALSE) +
    scale_fill_manual(values = model_colors, drop = FALSE) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_void(base_size = 10) +
    theme(legend.position = "right", legend.title = element_blank(), plot.title = element_text(hjust = 0, size = 14), plot.subtitle = element_text(hjust = 0, size = 9), plot.margin = margin(12, 36, 12, 36))
}

make_single_protocol_radar <- function(dt, model_name, model_color) {
  d <- copy(dt[as.character(mouse_model) == model_name])
  d[, axis_label := as.character(metric_label)]
  axis_levels <- rev(levels(dt$metric_label))
  d[, axis_label := factor(axis_label, levels = axis_levels)]
  axis_meta <- data.table(axis_label = factor(axis_levels, levels = axis_levels), axis_index = seq_along(axis_levels))
  axis_display <- c(
    "Mean Spearman rho" = "Mean rho",
    "Rank=1 fraction" = "Rank=1\nfraction",
    "-log10 global p" = "-log10 P",
    "Sensitivity retention" = "Sensitivity\nretention",
    "Low discordance" = "Low\ndiscordance"
  )
  axis_meta[, axis_display_label := axis_display[as.character(axis_label)]]
  axis_meta[is.na(axis_display_label), axis_display_label := as.character(axis_label)]
  axis_meta[, angle := pi / 2 - 2 * pi * (axis_index - 1) / length(axis_levels)]
  axis_meta[, x_end := cos(angle)]
  axis_meta[, y_end := sin(angle)]
  axis_meta[, x_label := 1.23 * cos(angle)]
  axis_meta[, y_label := 1.23 * sin(angle)]
  axis_meta[, hjust := fifelse(x_label > 0.1, 0, fifelse(x_label < -0.1, 1, 0.5))]
  axis_meta[, vjust := fifelse(y_label > 0.1, 0, fifelse(y_label < -0.1, 1, 0.5))]
  d <- merge(d, axis_meta[, .(axis_label, axis_index, angle)], by = "axis_label", all.x = TRUE, sort = FALSE)
  d[, radius := pmax(0, pmin(1, scaled_value))]
  d[, x := radius * cos(angle)]
  d[, y := radius * sin(angle)]
  d[, value_x := pmin(1.10, radius + 0.07) * cos(angle)]
  d[, value_y := pmin(1.10, radius + 0.07) * sin(angle)]
  d[, value_hjust := fifelse(value_x > 0.1, 0, fifelse(value_x < -0.1, 1, 0.5))]
  d[, value_vjust := fifelse(value_y > 0.1, 0, fifelse(value_y < -0.1, 1, 0.5))]
  setorder(d, axis_index)
  closed <- d[is.finite(x) & is.finite(y)]
  if (nrow(closed) >= 3L) closed <- rbind(closed, closed[1])
  grid <- rbindlist(lapply(c(0.25, 0.5, 0.75, 1), function(r) {
    theta <- seq(0, 2 * pi, length.out = 241)
    data.table(ring = r, x = r * cos(theta), y = r * sin(theta))
  }))
  ggplot() +
    geom_path(data = grid, aes(x = x, y = y, group = ring), color = "grey78", linewidth = 0.35) +
    geom_segment(data = axis_meta, aes(x = 0, y = 0, xend = x_end, yend = y_end), color = "grey78", linewidth = 0.35) +
    geom_polygon(data = closed, aes(x = x, y = y), fill = model_color, color = model_color, alpha = 0.86, linewidth = 0.9, na.rm = TRUE) +
    geom_path(data = closed, aes(x = x, y = y), color = model_color, linewidth = 1, na.rm = TRUE) +
    geom_point(data = d, aes(x = x, y = y), color = "white", fill = "white", size = 2, na.rm = TRUE) +
    geom_text(data = d, aes(x = value_x, y = value_y, label = raw_value_label, hjust = value_hjust, vjust = value_vjust), color = model_color, fontface = "bold", size = 3.6, na.rm = TRUE) +
    geom_text(data = axis_meta, aes(x = x_label, y = y_label, label = axis_display_label, hjust = hjust, vjust = vjust), color = "grey25", fontface = "bold", size = 4) +
    coord_equal(xlim = c(-1.45, 1.55), ylim = c(-1.35, 1.35), clip = "off") +
    labs(title = model_name, x = NULL, y = NULL) +
    theme_void(base_size = 10) +
    theme(legend.position = "none", plot.title = element_text(color = model_color, hjust = 0.5, size = 15, face = "bold"), plot.background = element_rect(fill = "white", color = NA), panel.background = element_rect(fill = "white", color = NA), plot.margin = margin(14, 28, 14, 28))
}

make_protocol_dimension_radar <- function(dt, model_levels, model_colors,
                                          title, subtitle) {
  d <- copy(dt)
  d[, mouse_model := factor(as.character(mouse_model), levels = model_levels)]
  d[, axis_label := as.character(metric_label)]
  axis_levels <- rev(levels(dt$metric_label))
  d[, axis_label := factor(axis_label, levels = axis_levels)]

  axis_meta <- data.table(
    axis_label = factor(axis_levels, levels = axis_levels),
    axis_index = seq_along(axis_levels)
  )
  axis_meta[, angle := pi / 2 - 2 * pi * (axis_index - 1) / length(axis_levels)]
  axis_meta[, x_end := cos(angle)]
  axis_meta[, y_end := sin(angle)]
  axis_meta[, x_label := 1.22 * cos(angle)]
  axis_meta[, y_label := 1.22 * sin(angle)]
  axis_meta[, hjust := fifelse(x_label > 0.1, 0, fifelse(x_label < -0.1, 1, 0.5))]
  axis_meta[, vjust := fifelse(y_label > 0.1, 0, fifelse(y_label < -0.1, 1, 0.5))]

  d <- merge(d, axis_meta[, .(axis_label, axis_index, angle)], by = "axis_label", all.x = TRUE, sort = FALSE)
  d[, radius := pmax(0, pmin(1, scaled_value))]
  d[!is.finite(radius), radius := NA_real_]
  d[, x := radius * cos(angle)]
  d[, y := radius * sin(angle)]
  setorder(d, mouse_model, axis_index)

  closed <- d[is.finite(x) & is.finite(y), {
    if (.N < 3L) .SD else rbind(.SD, .SD[1])
  }, by = mouse_model]

  grid <- rbindlist(lapply(c(0.25, 0.5, 0.75, 1), function(r) {
    theta <- seq(0, 2 * pi, length.out = 241)
    data.table(ring = r, x = r * cos(theta), y = r * sin(theta))
  }))
  ring_labels <- data.table(
    ring = c(0.25, 0.5, 0.75, 1),
    label = c("0.25", "0.50", "0.75", "1.00"),
    x = 0.04,
    y = c(0.25, 0.5, 0.75, 1)
  )

  ggplot() +
    geom_path(data = grid, aes(x = x, y = y, group = ring), color = "grey84", linewidth = 0.3) +
    geom_segment(
      data = axis_meta,
      aes(x = 0, y = 0, xend = x_end, yend = y_end),
      color = "grey84",
      linewidth = 0.3
    ) +
    geom_text(
      data = axis_meta,
      aes(x = x_label, y = y_label, label = axis_label, hjust = hjust, vjust = vjust),
      size = 3,
      color = "grey25"
    ) +
    geom_text(
      data = ring_labels,
      aes(x = x, y = y, label = label),
      size = 2.4,
      color = "grey45",
      hjust = 0
    ) +
    geom_polygon(
      data = closed,
      aes(x = x, y = y, group = mouse_model, color = mouse_model, fill = mouse_model),
      alpha = 0.08,
      linewidth = 0.7,
      na.rm = TRUE
    ) +
    geom_path(
      data = closed,
      aes(x = x, y = y, group = mouse_model, color = mouse_model),
      linewidth = 0.9,
      na.rm = TRUE
    ) +
    geom_point(
      data = d,
      aes(x = x, y = y, color = mouse_model),
      size = 2,
      na.rm = TRUE
    ) +
    coord_equal(xlim = c(-1.45, 1.55), ylim = c(-1.35, 1.35), clip = "off") +
    scale_color_manual(values = model_colors, drop = FALSE) +
    scale_fill_manual(values = model_colors, drop = FALSE) +
    labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    theme_void(base_size = 10) +
    theme(
      legend.position = "right",
      legend.title = element_blank(),
      plot.title = element_text(hjust = 0, size = 13),
      plot.subtitle = element_text(hjust = 0, size = 9),
      plot.margin = margin(12, 36, 12, 36)
    )
}
