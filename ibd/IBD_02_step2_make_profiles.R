source(file.path(Sys.getenv("SPIRE_IBD_CODE_DIR", unset="ibd"), "IBD_00_config.R"))

cell_level <- read_required(file.path(TABLE_DIR, "harmonized_cell_level_AUCell.csv"))
pathways <- read_required(file.path(TABLE_DIR, "shared_hallmark_pathways.csv"))$pathway

sample_level <- cell_level[, lapply(.SD, mean, na.rm = TRUE),
  by = .(source_dataset, model_id, sample_id, cell_type),
  .SDcols = pathways
]

model_profiles <- sample_level[, lapply(.SD, mean, na.rm = TRUE),
  by = .(model_id, cell_type),
  .SDcols = pathways
]
model_profiles <- merge(
  CJ(model_id = MODEL_ORDER, cell_type = TARGET_CELLTYPES, unique = TRUE),
  model_profiles,
  by = c("model_id", "cell_type"),
  all.x = TRUE,
  sort = FALSE
)

z_profiles <- scale_pathways_by_model(model_profiles, pathways)
z_verification <- z_profiles[, rbindlist(lapply(pathways, function(p) {
  data.table(
    pathway = p,
    z_mean_across_celltypes = mean(get(p), na.rm = TRUE),
    z_sd_across_celltypes = stats::sd(get(p), na.rm = TRUE)
  )
})), by = model_id]

fwrite(sample_level, file.path(TABLE_DIR, "sample_level_mean_AUCell.csv"))
fwrite(model_profiles, file.path(TABLE_DIR, "model_equal_sample_mean_AUCell.csv"))
fwrite(z_profiles, file.path(TABLE_DIR, "zscore_model_profiles_wide.csv"))
fwrite(z_verification, file.path(QC_DIR, "zscore_verification.csv"))

message("Step 2 complete.")
