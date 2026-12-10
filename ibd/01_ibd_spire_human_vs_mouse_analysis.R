options(stringsAsFactors = FALSE)

# IBD SPIRE analysis
# Purpose:
# Compare human involved IBD against mouse IBD models using the same
# five-dimension SPIRE logic used for RA-Scores.
#
# Human reference:
#   GSE134809_involved_hallmark50_AUCell_scores_by_cell.csv
#
# Mouse models:
#   GSE193342 DSS_day6 + DSS_day7 + DSS_day9   -> Acute_DSS_IBD
#   GSE193342 DSS_day18 + DSS_day19 + DSS_day23 -> Chronic_DSS_IBD
#   GSE193342 l10_colitis                       -> IL10_KO_spontaneous_IBD
#   GSE255350 TNFDARE                           -> TNFDARE_spontaneous_IBD
#
# Target dimensions:
#   T cell, B cell, Macrophage, DC, Fibroblast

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

TARGET_CELLTYPES <- c("T cell", "B cell", "Macrophage", "DC", "Fibroblast")
REFERENCE_MODEL <- "Human_IBD"
MOUSE_MODELS <- c("Acute_DSS_IBD", "Chronic_DSS_IBD", "IL10_KO_spontaneous_IBD", "TNFDARE_spontaneous_IBD")
MODEL_ORDER <- c(REFERENCE_MODEL, MOUSE_MODELS)
PLOT_MODEL_ORDER <- MOUSE_MODELS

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
  if (!file.exists(path)) {
    stop("Cannot find required file:\n", path, call. = FALSE)
  }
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

sanitize_filename <- function(x) {
  gsub("[^A-Za-z0-9_.-]+", "_", x)
}

first_existing_col <- function(dt, candidates) {
  found <- intersect(candidates, names(dt))
  if (length(found) == 0L) return(NULL)
  found[1]
}

canonical_cell_type <- function(x) {
  z <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(z))
  out[grepl("\\bt\\s*cell\\b|\\btcell\\b|\\bt_cell\\b|\\bcd4\\b|\\bcd8\\b", z)] <- "T cell"
  out[grepl("\\bb\\s*cell\\b|\\bbcell\\b|\\bb_cell\\b|\\bplasma\\b", z)] <- "B cell"
  out[grepl("macrophage|macro|monocyte|myeloid", z)] <- "Macrophage"
  out[grepl("dendritic|\\bdc\\b|c dendritic", z)] <- "DC"
  out[grepl("fibroblast|fibro|stromal|mesenchymal", z)] <- "Fibroblast"
  out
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

spearman_pair <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3L) return(NA_real_)
  suppressWarnings(stats::cor(x[ok], y[ok], method = "spearman"))
}

sig_label <- function(q) {
  fifelse(
    is.na(q), "",
    fifelse(q <= 0.001, "***",
      fifelse(q <= 0.01, "**",
        fifelse(q <= 0.05, "*", "")
      )
    )
  )
}

minmax_scale <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  rng <- range(x, na.rm = TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2]) || rng[1] == rng[2]) {
    return(rep(0.5, length(x)))
  }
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
      ifelse(
        metric == "rank1_self_match_fraction",
        sprintf("%.2f", value),
        ifelse(metric == "global_structure_neg_log10_p", sprintf("%.2f", value), sprintf("%.1f", value))
      )
    )
  )
}

standardize_human <- function(path) {
  dt <- read_required(path)
  pathways <- grep("^HALLMARK_", names(dt), value = TRUE)
  dt[, model_id := REFERENCE_MODEL]
  dt[, source_dataset := "GSE134809"]
  dt[, sample_id := as.character(GSM)]
  dt[, cell_type_raw := as.character(major_celltype)]
  dt[, cell_type := canonical_cell_type(cell_type_raw)]
  keep_cols <- c("cell_id", "source_dataset", "model_id", "sample_id", "cell_type_raw", "cell_type", pathways)
  dt[, ..keep_cols]
}

standardize_dss_il10 <- function(path) {
  dt <- read_required(path)
  pathways <- grep("^HALLMARK_", names(dt), value = TRUE)
  label_col <- first_existing_col(dt, c("sample_label", "day_group"))
  if (is.null(label_col)) stop("Cannot find sample_label/day_group in DSS/IL10 file.", call. = FALSE)
  dt[, model_id := NA_character_]
  dt[get(label_col) %in% c("DSS_day6", "DSS_day7", "DSS_day9"), model_id := "Acute_DSS_IBD"]
  dt[get(label_col) %in% c("DSS_day18", "DSS_day19", "DSS_day23"), model_id := "Chronic_DSS_IBD"]
  dt[tolower(get(label_col)) %in% c("l10_colitis", "il10_colitis", "il10ko_colitis", "il10_ko_colitis"), model_id := "IL10_KO_spontaneous_IBD"]
  dt <- dt[!is.na(model_id)]
  dt[, source_dataset := "GSE193342"]
  dt[, sample_id := paste0("GSE193342_", get(label_col), "_", sample)]
  dt[, cell_type_raw := as.character(celltype)]
  dt[, cell_type := canonical_cell_type(cell_type_raw)]
  keep_cols <- c("cell_id", "source_dataset", "model_id", "sample_id", "cell_type_raw", "cell_type", pathways)
  dt[, ..keep_cols]
}

standardize_tnfdare <- function(path) {
  dt <- read_required(path)
  pathways <- grep("^HALLMARK_", names(dt), value = TRUE)
  dt[, model_id := "TNFDARE_spontaneous_IBD"]
  dt[, source_dataset := "GSE255350"]
  dt[, sample_id := paste0("GSE255350_", sample)]
  label_cols <- intersect(c("cell_type", "major_anno", "annotation"), names(dt))
  dt[, cell_type_raw := do.call(paste, c(.SD, sep = " | ")), .SDcols = label_cols]
  dt[, cell_type := canonical_cell_type(cell_type_raw)]
  keep_cols <- c("cell_id", "source_dataset", "model_id", "sample_id", "cell_type_raw", "cell_type", pathways)
  dt[, ..keep_cols]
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

run_pairwise_permutation <- function(z_profiles, pathways, n_perm = N_PAIRWISE_PERMUTATIONS) {
  set.seed(PERMUTATION_SEED)
  human <- z_profiles[model_id == REFERENCE_MODEL]
  mouse <- z_profiles[model_id %in% MOUSE_MODELS]
  pairs <- CJ(mouse_model = MOUSE_MODELS, human_cell_type = TARGET_CELLTYPES, mouse_cell_type = TARGET_CELLTYPES, unique = TRUE)
  rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
    mid <- pairs$mouse_model[i]
    hct <- pairs$human_cell_type[i]
    mct <- pairs$mouse_cell_type[i]
    hv <- as.numeric(human[cell_type == hct, ..pathways])
    mv <- as.numeric(mouse[model_id == mid & cell_type == mct, ..pathways])
    obs <- spearman_pair(hv, mv)
    if (!is.finite(obs)) {
      return(data.table(
        mouse_model = mid, human_cell_type = hct, mouse_cell_type = mct,
        observed_spearman_rho = NA_real_, p_value_two_sided = NA_real_, p_value_greater = NA_real_
      ))
    }
    null <- replicate(n_perm, spearman_pair(hv, sample(mv)))
    data.table(
      mouse_model = mid,
      human_cell_type = hct,
      mouse_cell_type = mct,
      observed_spearman_rho = obs,
      p_value_two_sided = (sum(abs(null) >= abs(obs), na.rm = TRUE) + 1) / (sum(is.finite(null)) + 1),
      p_value_greater = (sum(null >= obs, na.rm = TRUE) + 1) / (sum(is.finite(null)) + 1)
    )
  }))
}

run_global_permutation <- function(cor_long, n_perm = N_GLOBAL_PERMUTATIONS) {
  set.seed(PERMUTATION_SEED + 1L)
  null_dt <- rbindlist(lapply(MOUSE_MODELS, function(mid) {
    d <- cor_long[mouse_model == mid & is.finite(spearman_rho)]
    rbindlist(lapply(seq_len(n_perm), function(iter) {
      map <- data.table(
        mouse_cell_type = TARGET_CELLTYPES,
        shuffled_mouse_cell_type = sample(TARGET_CELLTYPES)
      )
      x <- merge(d, map, by = "mouse_cell_type", all.x = TRUE, sort = FALSE)
      x[, shuffled_matched := human_cell_type == shuffled_mouse_cell_type]
      matched <- x[shuffled_matched == TRUE, spearman_rho]
      mismatched <- x[shuffled_matched == FALSE, spearman_rho]
      data.table(
        mouse_model = mid,
        iteration = iter,
        null_matched_minus_mismatched = mean(matched, na.rm = TRUE) - mean(mismatched, na.rm = TRUE)
      )
    }))
  }))

  obs <- cor_long[, {
    matched <- spearman_rho[matched_cell_type == TRUE & is.finite(spearman_rho)]
    mismatched <- spearman_rho[matched_cell_type == FALSE & is.finite(spearman_rho)]
    data.table(observed_matched_minus_mismatched = mean(matched, na.rm = TRUE) - mean(mismatched, na.rm = TRUE))
  }, by = mouse_model]

  stats <- merge(obs, null_dt[, .(
    p_value_greater = (sum(null_matched_minus_mismatched >= obs[mouse_model == .BY$mouse_model, observed_matched_minus_mismatched], na.rm = TRUE) + 1) / (.N + 1),
    p_value_two_sided = (sum(abs(null_matched_minus_mismatched) >= abs(obs[mouse_model == .BY$mouse_model, observed_matched_minus_mismatched]), na.rm = TRUE) + 1) / (.N + 1)
  ), by = mouse_model], by = "mouse_model", all.x = TRUE, sort = FALSE)
  stats[, q_value_BH_greater := stats::p.adjust(p_value_greater, method = "BH")]
  stats[, q_value_BH_two_sided := stats::p.adjust(p_value_two_sided, method = "BH")]
  list(global_summary = stats, global_null = null_dt)
}

make_pathway_driver_tables <- function(z_profiles, matched_sig, pathways) {
  human <- z_profiles[model_id == REFERENCE_MODEL]
  mouse <- z_profiles[model_id %in% MOUSE_MODELS]
  driver <- rbindlist(lapply(MOUSE_MODELS, function(mid) {
    rbindlist(lapply(TARGET_CELLTYPES, function(ct) {
      hrow <- human[cell_type == ct]
      mrow <- mouse[model_id == mid & cell_type == ct]
      if (nrow(hrow) == 0L || nrow(mrow) == 0L) return(NULL)
      data.table(
        mouse_model = mid,
        cell_type = ct,
        pathway = pathways,
        human_z = as.numeric(hrow[, ..pathways]),
        mouse_z = as.numeric(mrow[, ..pathways])
      )
    }))
  }), use.names = TRUE)

  driver[, product_contribution := human_z * mouse_z]
  driver[, abs_difference := abs(human_z - mouse_z)]
  driver[, direction_class := fifelse(
    human_z > 0 & mouse_z > 0, "Concordantly UP",
    fifelse(human_z < 0 & mouse_z < 0, "Concordantly DOWN", "Discordant")
  )]
  driver[, concordant := direction_class != "Discordant"]
  driver <- merge(
    driver,
    matched_sig[, .(mouse_model, cell_type = human_cell_type, observed_spearman_rho, p_value_two_sided, q_value_BH_within_model)],
    by = c("mouse_model", "cell_type"),
    all.x = TRUE,
    sort = FALSE
  )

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

  list(driver = driver, summary = summary, model_summary = model_summary)
}

run_sensitivity <- function(model_profiles, all_pathways) {
  broad <- unique(unlist(lapply(BROAD_PATHWAY_PATTERNS, function(p) grep(p, all_pathways, value = TRUE))))
  without_broad <- setdiff(all_pathways, broad)
  analyses <- list(full_50_pathways = all_pathways, without_broad_pathways = without_broad)

  sensitivity_model <- rbindlist(lapply(names(analyses), function(aname) {
    z <- scale_pathways_by_model(model_profiles, analyses[[aname]])
    cor_long <- make_correlation_long(z, analyses[[aname]])
    s <- summarize_correlations(cor_long)$model_summary
    s[, analysis_name := aname]
    s
  }), use.names = TRUE, fill = TRUE)

  leave_one <- rbindlist(lapply(TARGET_CELLTYPES, function(left_out) {
    keep_ct <- setdiff(TARGET_CELLTYPES, left_out)
    z <- scale_pathways_by_model(model_profiles[cell_type %in% keep_ct], all_pathways)
    cor_long <- make_correlation_long(z, all_pathways, target_celltypes = keep_ct)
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

  list(model_summary = sensitivity_model, leave_one = leave_one, retention = retention, retention_model = retention_model)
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

message("Reading and standardizing AUCell inputs...")
human_cells <- standardize_human(HUMAN_FILE)
dss_il10_cells <- standardize_dss_il10(DSS_IL10_FILE)
tnfdare_cells <- standardize_tnfdare(TNFDARE_FILE)

pathways <- Reduce(intersect, list(
  grep("^HALLMARK_", names(human_cells), value = TRUE),
  grep("^HALLMARK_", names(dss_il10_cells), value = TRUE),
  grep("^HALLMARK_", names(tnfdare_cells), value = TRUE)
))
if (length(pathways) < 10L) stop("Too few shared HALLMARK pathways detected.", call. = FALSE)

cell_level <- rbindlist(list(human_cells, dss_il10_cells, tnfdare_cells), use.names = TRUE, fill = TRUE)
cell_level[, model_id := factor(model_id, levels = MODEL_ORDER)]

celltype_mapping_qc <- cell_level[, .N, by = .(source_dataset, model_id, cell_type_raw, cell_type)][order(source_dataset, model_id, cell_type, -N)]
target_cell_coverage <- cell_level[, .N, by = .(model_id, cell_type)][order(model_id, cell_type)]
fwrite(celltype_mapping_qc, file.path(QC_DIR, "celltype_mapping_qc.csv"))
fwrite(target_cell_coverage, file.path(QC_DIR, "target_cell_coverage_cell_counts.csv"))

cell_level <- cell_level[!is.na(cell_type) & cell_type %in% TARGET_CELLTYPES]
if (nrow(cell_level) == 0L) stop("No cells remained after target cell-type mapping.", call. = FALSE)

sample_level <- cell_level[, lapply(.SD, mean, na.rm = TRUE), by = .(source_dataset, model_id, sample_id, cell_type), .SDcols = pathways]
model_profiles <- sample_level[, lapply(.SD, mean, na.rm = TRUE), by = .(model_id, cell_type), .SDcols = pathways]
model_profiles <- merge(
  CJ(model_id = MODEL_ORDER, cell_type = TARGET_CELLTYPES, unique = TRUE),
  model_profiles,
  by = c("model_id", "cell_type"),
  all.x = TRUE,
  sort = FALSE
)

z_profiles <- scale_pathways_by_model(model_profiles, pathways)
z_verification <- z_profiles[, rbindlist(lapply(pathways, function(p) {
  data.table(pathway = p, z_mean_across_celltypes = mean(get(p), na.rm = TRUE), z_sd_across_celltypes = stats::sd(get(p), na.rm = TRUE))
})), by = model_id]

fwrite(sample_level, file.path(TABLE_DIR, "sample_level_mean_AUCell.csv"))
fwrite(model_profiles, file.path(TABLE_DIR, "model_equal_sample_mean_AUCell.csv"))
fwrite(z_profiles, file.path(TABLE_DIR, "zscore_model_profiles_wide.csv"))
fwrite(z_verification, file.path(QC_DIR, "zscore_verification.csv"))

message("Computing human IBD vs mouse model Spearman matrices...")
cor_long <- make_correlation_long(z_profiles, pathways)
cor_summary <- summarize_correlations(cor_long)
matched_cor <- cor_summary$matched
self_rank <- cor_summary$self_rank
model_cor_summary <- cor_summary$model_summary

message("Running pairwise pathway-label permutations...")
pairwise_perm <- run_pairwise_permutation(z_profiles, pathways)
pairwise_perm[, q_value_BH_all_pairs := stats::p.adjust(p_value_two_sided, method = "BH")]
pairwise_perm[, q_value_BH_within_model := stats::p.adjust(p_value_two_sided, method = "BH"), by = mouse_model]
matched_sig <- pairwise_perm[human_cell_type == mouse_cell_type]

message("Running global cell-label permutations...")
global_perm <- run_global_permutation(cor_long)
global_summary <- global_perm$global_summary
global_null <- global_perm$global_null

message("Running pathway driver and sensitivity analyses...")
pathway_driver_results <- make_pathway_driver_tables(z_profiles, matched_sig, pathways)
sensitivity <- run_sensitivity(model_profiles, pathways)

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
  n_available_matched_celltypes = sum(is.finite(matched_rho)),
  n_significant_matched_celltypes = sum(significant_q05, na.rm = TRUE)
), by = mouse_model]
self_rank_summary <- self_rank[, .(
  n_rank1_self_matches = sum(self_rank == 1L, na.rm = TRUE),
  mean_self_rho = mean(self_rho, na.rm = TRUE),
  median_self_rho = stats::median(self_rho, na.rm = TRUE)
), by = mouse_model]

final_model_summary <- Reduce(
  function(x, y) merge(x, y, by = "mouse_model", all = TRUE, sort = FALSE),
  list(
    coverage_summary,
    model_cor_summary,
    self_rank_summary,
    global_summary,
    pathway_driver_results$model_summary,
    sensitivity$retention_model
  )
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
protocol_metric_scaled <- copy(protocol_metric_raw)
protocol_metric_scaled[, mean_matched_rho := minmax_scale(mean_matched_rho)]
protocol_metric_scaled[, rank1_self_match_fraction := minmax_scale(rank1_self_match_fraction)]
protocol_metric_scaled[, global_structure_neg_log10_p := minmax_scale(global_structure_neg_log10_p)]
protocol_metric_scaled[, sensitivity_retention_ratio := minmax_scale(sensitivity_retention_ratio)]
protocol_metric_scaled[, discordant_pathway_count := minmax_scale_reverse(discordant_pathway_count)]
metric_names <- setdiff(names(protocol_metric_raw), "mouse_model")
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

fwrite(cor_long, file.path(TABLE_DIR, "all_humanIBD_vs_mouse_spearman_long.csv"))
fwrite(matched_cor, file.path(TABLE_DIR, "matched_celltype_correlations.csv"))
fwrite(self_rank, file.path(TABLE_DIR, "self_match_ranks.csv"))
fwrite(pairwise_perm, file.path(TABLE_DIR, "pairwise_pathway_permutation_results.csv"))
fwrite(matched_sig, file.path(TABLE_DIR, "matched_celltype_significance.csv"))
fwrite(global_summary, file.path(TABLE_DIR, "global_matched_vs_mismatched_permutation.csv"))
fwrite(global_null, file.path(TABLE_DIR, "global_null_distribution.csv"))
fwrite(pathway_driver_results$driver, file.path(TABLE_DIR, "pathway_driver_all_pairs.csv"))
fwrite(pathway_driver_results$summary, file.path(TABLE_DIR, "pathway_concordance_summary.csv"))
fwrite(pathway_driver_results$model_summary, file.path(TABLE_DIR, "model_pathway_summary.csv"))
fwrite(sensitivity$model_summary, file.path(TABLE_DIR, "sensitivity_model_summary.csv"))
fwrite(sensitivity$leave_one, file.path(TABLE_DIR, "sensitivity_leave_one_celltype_out_summary.csv"))
fwrite(sensitivity$retention, file.path(TABLE_DIR, "sensitivity_retention_summary.csv"))
fwrite(final_model_summary, file.path(TABLE_DIR, "final_model_summary.csv"))
fwrite(final_matched_celltype_summary, file.path(TABLE_DIR, "final_matched_celltype_summary.csv"))
fwrite(protocol_metric_raw, file.path(TABLE_DIR, "protocol_dimension_table_raw.csv"))
fwrite(protocol_metric_scaled, file.path(TABLE_DIR, "protocol_dimension_table_scaled.csv"))
fwrite(protocol_metric_long, file.path(TABLE_DIR, "protocol_dimension_radar_table.csv"))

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

dot_dt <- copy(final_matched_celltype_summary)
dot_dt[, mouse_model := factor(mouse_model, levels = MOUSE_MODELS)]
dot_dt[, cell_type := factor(cell_type, levels = rev(TARGET_CELLTYPES))]
dot_dt[, abs_rho := abs(matched_rho)]
fig_dot <- ggplot(dot_dt, aes(x = mouse_model, y = cell_type)) +
  geom_point(aes(size = abs_rho, color = matched_rho), na.rm = TRUE) +
  geom_text(aes(label = significance), nudge_x = 0.25, size = 4, na.rm = TRUE) +
  scale_color_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1), na.value = "grey70", name = "Matched rho", guide = guide_colourbar(raster = FALSE)) +
  scale_size_continuous(range = c(2, 7), name = "|Matched rho|") +
  labs(title = "Matched cell-type correlations", subtitle = "* q<=0.05, ** q<=0.01, *** q<=0.001; BH adjusted within each model", x = "Mouse model", y = "Cell type") +
  theme_bw(base_size = 10) +
  theme(panel.grid.major = element_line(color = "grey90", linewidth = 0.25), panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(hjust = 0))
save_vector_pdf(fig_dot, "IBD_FigureX_D_matched_celltype_dotplot", width = 8, height = 6)

self_plot <- copy(self_rank)
self_plot[, mouse_model := factor(mouse_model, levels = MOUSE_MODELS)]
self_plot[, human_cell_type := factor(human_cell_type, levels = rev(TARGET_CELLTYPES))]
fig_rank <- ggplot(self_plot, aes(x = mouse_model, y = human_cell_type, fill = self_rank)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = ifelse(is.na(self_rank), "NA", as.character(self_rank))), size = 3) +
  scale_fill_gradient(low = "#B2182B", high = "#FEE8C8", na.value = "grey85", name = "Self-match rank", guide = guide_colourbar(raster = FALSE)) +
  labs(title = "Self-match rank of each human IBD cell type", x = "Mouse model", y = "Human IBD cell type") +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(hjust = 0))
save_vector_pdf(fig_rank, "IBD_FigureX_E_self_match_rank_heatmap", width = 7.5, height = 6)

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

fig_protocol_radar <- make_radar(
  dt = protocol_metric_long,
  model_col = "mouse_model",
  axis_col = "metric_label",
  value_col = "scaled_value",
  axis_levels = rev(levels(protocol_metric_long$metric_label)),
  model_levels = MOUSE_MODELS,
  model_colors = MODEL_COLORS,
  title = "IBD Figure Y-B. Protocol-dimension radar",
  subtitle = "Axes use min-max scaled values; raw values are exported in the companion table"
)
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
grDevices::pdf(file.path(FIG_DIR, "IBD_FigureY_B_protocol_dimension_individual_radars.pdf"), width = 12.8, height = 9.2, onefile = TRUE, useDingbats = FALSE, colormodel = "rgb", bg = "white")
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
  sensitivity$model_summary[, .(mouse_model, analysis_name, mean_matched_rho)],
  sensitivity$leave_one[, .(mouse_model, analysis_name, mean_matched_rho)],
  use.names = TRUE
)
sensitivity_levels <- c("full_50_pathways", "without_broad_pathways", paste0("leave_out_", TARGET_CELLTYPES))
sensitivity_heatmap[, analysis_name := factor(analysis_name, levels = sensitivity_levels)]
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

top_pathways <- pathway_driver_results$driver[
  direction_class %in% c("Concordantly UP", "Concordantly DOWN", "Discordant"),
  .(mean_abs_product_contribution = mean(abs(product_contribution), na.rm = TRUE)),
  by = .(direction_class, pathway)
][order(direction_class, -mean_abs_product_contribution), head(.SD, 8), by = direction_class]
pathway_heatmap <- merge(pathway_driver_results$driver, top_pathways[, .(direction_class, pathway)], by = c("direction_class", "pathway"), all = FALSE, sort = FALSE)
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
  panel = c(
    "X-C", "X-D", "X-E", "Y-A", "Y-B radar", "Y-B dotplot", "Y-B individual radars",
    paste0("Y-B individual radar: ", MOUSE_MODELS), "Y-C", "Y-D", "Y-E"
  ),
  file = file.path(FIG_DIR, c(
    "IBD_FigureX_C_correlation_heatmaps.pdf",
    "IBD_FigureX_D_matched_celltype_dotplot.pdf",
    "IBD_FigureX_E_self_match_rank_heatmap.pdf",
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
fwrite(panel_manifest, file.path(TABLE_DIR, "figure_panel_manifest.csv"))

saveRDS(
  list(
    cell_level = cell_level,
    sample_level = sample_level,
    model_profiles = model_profiles,
    z_profiles = z_profiles,
    cor_long = cor_long,
    matched_cor = matched_cor,
    self_rank = self_rank,
    pairwise_perm = pairwise_perm,
    global_summary = global_summary,
    global_null = global_null,
    pathway_driver_results = pathway_driver_results,
    sensitivity = sensitivity,
    final_model_summary = final_model_summary,
    final_matched_celltype_summary = final_matched_celltype_summary,
    protocol_metric_raw = protocol_metric_raw,
    protocol_metric_scaled = protocol_metric_scaled,
    protocol_metric_long = protocol_metric_long,
    target_celltypes = TARGET_CELLTYPES
  ),
  file.path(OUT_DIR, "ibd_spire_human_vs_mouse_results.rds")
)

message("IBD SPIRE analysis complete.")
message("Output directory: ", normalizePath(OUT_DIR, winslash = "/", mustWork = FALSE))
message("Key tables:")
message("  - tables/final_model_summary.csv")
message("  - tables/final_matched_celltype_summary.csv")
message("  - tables/all_humanIBD_vs_mouse_spearman_long.csv")
message("  - qc/celltype_mapping_qc.csv")
message("Figures:")
message("  - figures/IBD_FigureX_C_correlation_heatmaps.pdf")
message("  - figures/IBD_FigureY_A_celltype_matched_rho_radar.pdf")
message("  - figures/IBD_FigureY_B_protocol_dimension_radar.pdf")
message("  - figures/IBD_FigureY_B_protocol_dimension_dotplot.pdf")
message("  - figures/IBD_FigureY_B_protocol_dimension_individual_radars.pdf")
