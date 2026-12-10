source(file.path(Sys.getenv("SPIRE_IBD_CODE_DIR", unset="ibd"), "IBD_00_config.R"))

standardize_human <- function(path) {
  dt <- read_required(path)
  pathways <- grep("^HALLMARK_", names(dt), value = TRUE)
  dt[, model_id := REFERENCE_MODEL]
  dt[, source_dataset := "GSE134809"]
  dt[, sample_id := as.character(GSM)]
  dt[, cell_type_raw := as.character(major_celltype)]
  dt[, cell_type := canonical_cell_type(cell_type_raw)]
  dt[, c("cell_id", "source_dataset", "model_id", "sample_id", "cell_type_raw", "cell_type", pathways), with = FALSE]
}

standardize_dss_il10 <- function(path) {
  dt <- read_required(path)
  pathways <- grep("^HALLMARK_", names(dt), value = TRUE)
  label_col <- if ("sample_label" %in% names(dt)) "sample_label" else "day_group"
  dt[, model_id := NA_character_]
  dt[get(label_col) %in% c("DSS_day6", "DSS_day7", "DSS_day9"), model_id := "Acute_DSS_IBD"]
  dt[get(label_col) %in% c("DSS_day18", "DSS_day19", "DSS_day23"), model_id := "Chronic_DSS_IBD"]
  dt[tolower(get(label_col)) %in% c("l10_colitis", "il10_colitis", "il10ko_colitis", "il10_ko_colitis"), model_id := "IL10_KO_spontaneous_IBD"]
  dt <- dt[!is.na(model_id)]
  dt[, source_dataset := "GSE193342"]
  dt[, sample_id := paste0("GSE193342_", get(label_col), "_", sample)]
  dt[, cell_type_raw := as.character(celltype)]
  dt[, cell_type := canonical_cell_type(cell_type_raw)]
  dt[, c("cell_id", "source_dataset", "model_id", "sample_id", "cell_type_raw", "cell_type", pathways), with = FALSE]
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
  dt[, c("cell_id", "source_dataset", "model_id", "sample_id", "cell_type_raw", "cell_type", pathways), with = FALSE]
}

human_cells <- standardize_human(HUMAN_FILE)
dss_il10_cells <- standardize_dss_il10(DSS_IL10_FILE)
tnfdare_cells <- standardize_tnfdare(TNFDARE_FILE)

pathways <- Reduce(intersect, list(
  grep("^HALLMARK_", names(human_cells), value = TRUE),
  grep("^HALLMARK_", names(dss_il10_cells), value = TRUE),
  grep("^HALLMARK_", names(tnfdare_cells), value = TRUE)
))

cell_level <- rbindlist(list(human_cells, dss_il10_cells, tnfdare_cells), use.names = TRUE, fill = TRUE)
cell_level[, model_id := factor(model_id, levels = MODEL_ORDER)]

celltype_mapping_qc <- cell_level[, .N, by = .(source_dataset, model_id, cell_type_raw, cell_type)][order(source_dataset, model_id, cell_type, -N)]
target_cell_coverage_all <- cell_level[, .N, by = .(model_id, cell_type)][order(model_id, cell_type)]

cell_level <- cell_level[!is.na(cell_type) & cell_type %in% TARGET_CELLTYPES]
target_cell_coverage_filtered <- cell_level[, .N, by = .(model_id, cell_type)][order(model_id, cell_type)]

fwrite(cell_level, file.path(TABLE_DIR, "harmonized_cell_level_AUCell.csv"))
fwrite(data.table(pathway = pathways), file.path(TABLE_DIR, "shared_hallmark_pathways.csv"))
fwrite(celltype_mapping_qc, file.path(QC_DIR, "celltype_mapping_qc.csv"))
fwrite(target_cell_coverage_all, file.path(QC_DIR, "target_cell_coverage_before_filter.csv"))
fwrite(target_cell_coverage_filtered, file.path(QC_DIR, "target_cell_coverage_after_filter.csv"))

message("Step 1 complete.")
message("Output: ", normalizePath(OUT_DIR, winslash = "/", mustWork = FALSE))
