# Environment and dependencies

**Recovery reproduction environment:** Windows 11 x64; R 4.6.2; data.table 1.18.6.1, recorded on 2026-11-23 for Step 1–3. These are not proven versions of the original analysis environment. No original Python environment was recovered; the released core workflow is R based.

Steps 1–4 and R0/R1/R2/R3/R5 load `data.table`. Steps 5–8 and the IBD plotting workflow also load `ggplot2`; verify the installed compatible version with `packageVersion("ggplot2")`. Upstream single-cell and AUCell source processing additionally imports Seurat, SeuratObject, Matrix, AUCell, GSEABase, AnnotationDbi, org.Hs.eg.db, dplyr, patchwork, ggrepel, harmony and hdf5r in dataset-specific scripts. These upstream package versions have not been recovered and those personal-path scripts are not part of this public release.

On a supported R installation, install `data.table` and `ggplot2` through CRAN or the institution's approved repository, then save `sessionInfo()` with each run. Recovered `data.table` 1.18.6.1 is a reference version; a different installed version must be described as a compatibility environment, not the historical one. Example testing in this release records its actual tested package versions in `docs/qc.md`.
