#!/usr/bin/env Rscript
# Lettuce paired Young-Mature phenotype audit for downstream GxStage analysis.
# This script audits and exports paired phenotypes only; it does NOT fit a GWAS model.
# Input .phe files must contain Taxa and one column per metabolite/feature.

suppressPackageStartupMessages({
  library(data.table)
})

# ---------------- USER SETTINGS ----------------
ROOT <- Sys.getenv("LETTUCE_NORMALIZED_ROOT", unset = "path/to/GWAS_normalized_Data")
if (!dir.exists(ROOT)) {
  stop("Set LETTUCE_NORMALIZED_ROOT to the directory containing the MAF_0.05_GWAS folder. Current value: ", ROOT)
}
G_DIR <- file.path(ROOT, "MAF_0.05_GWAS")
OUT <- file.path(ROOT, "GxStage_paired_phenotype_audit")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

DATASETS <- list(
  widely = list(
    young = file.path(G_DIR, "Normalized_values_Targeted_E_BUK_1905_baby-leaf-Young_MAF05"),
    mature = file.path(G_DIR, "Normalized_values_Targeted_BUL_EPR_1905_whole_head_maturity_Mature_MAF05")
  ),
  anthocyanidins = list(
    young = file.path(G_DIR, "Normalized_values_EPT_EPV_3_anthocyanidins_Young_MAF05"),
    mature = file.path(G_DIR, "Normalized_values_EPW_EPY_3_anthocyanidins_Mature_MAF05")
  ),
  phytohormones = list(
    young = file.path(G_DIR, "Normalized_values_EPZ_ETJ_89_Phytohormones_Young_MAF05"),
    mature = file.path(G_DIR, "Normalized_values_ETK_EWU_89_Phytohormones_Mature_MAF05")
  )
)

# Genotype and PCA paths are documented as potential inputs for a future model-fitting
# workflow. They are NOT read or used by this phenotype-audit script.
PILOT_FEATURES <- NULL    # e.g. c("pmb0542", "Zblp002068"); NULL audits all paired features
MIN_PAIRED_N <- 100
EXCLUDE_GBS <- c("GBS-329", "GBS-330")
LOST_GBS <- c("GBS-361", "GBS-362")

# ---------------- HELPERS ----------------
find_phe <- function(folder) {
  if (!dir.exists(folder)) stop("Dataset directory does not exist: ", folder)
  ff <- list.files(folder, pattern = "\\.phe$", recursive = TRUE, full.names = TRUE)
  if (length(ff) != 1L) {
    stop("Expected exactly one .phe in ", folder, "; found ", length(ff),
         ". Set an explicit file path if there are multiple .phe files.")
  }
  ff
}

read_phe <- function(file) {
  x <- fread(file, check.names = FALSE)
  if (!"Taxa" %in% names(x)) setnames(x, 1L, "Taxa")
  x[, Taxa := as.character(Taxa)]
  if (anyDuplicated(x$Taxa)) stop("Duplicate Taxa in ", file)
  x
}

# ---------------- PAIRED PHENOTYPE AUDIT ----------------
audit_rows <- list()
feature_pairs <- list()

for (ds in names(DATASETS)) {
  yfile <- find_phe(DATASETS[[ds]]$young)
  ofile <- find_phe(DATASETS[[ds]]$mature)
  y <- read_phe(yfile)
  o <- read_phe(ofile)

  features <- intersect(setdiff(names(y), "Taxa"), setdiff(names(o), "Taxa"))
  if (!length(features)) stop("No shared feature columns for dataset ", ds)

  # Match by Taxa, never row order
  ids <- intersect(y$Taxa, o$Taxa)
  ids <- setdiff(ids, EXCLUDE_GBS)
  y <- y[match(ids, Taxa)]
  o <- o[match(ids, Taxa)]

  # Documentation reports these accessions were lost during metabolomics processing.
  y[Taxa %in% LOST_GBS, (features) := NA_real_]
  o[Taxa %in% LOST_GBS, (features) := NA_real_]

  if (!is.null(PILOT_FEATURES)) features <- intersect(features, PILOT_FEATURES)

  for (f in features) {
    yy <- suppressWarnings(as.numeric(y[[f]]))
    oo <- suppressWarnings(as.numeric(o[[f]]))
    ok <- is.finite(yy) & is.finite(oo)
    n <- sum(ok)
    audit_rows[[length(audit_rows) + 1L]] <- data.table(
      dataset = ds, feature = f, young_file = yfile, mature_file = ofile,
      n_young = sum(is.finite(yy)), n_mature = sum(is.finite(oo)),
      n_paired = n, young_zero = sum(yy == 0, na.rm = TRUE),
      mature_zero = sum(oo == 0, na.rm = TRUE),
      delta_sd = if (n >= 2L) sd(oo[ok] - yy[ok]) else NA_real_,
      eligible_min_n = n >= MIN_PAIRED_N
    )
    if (n >= MIN_PAIRED_N) {
      feature_pairs[[paste(ds, f, sep = "::")]] <- data.table(
        Taxa = ids[ok], dataset = ds, feature = f,
        Young = yy[ok], Mature = oo[ok], Delta_Old_minus_Young = oo[ok] - yy[ok]
      )
    }
  }
}

audit <- rbindlist(audit_rows, fill = TRUE)
fwrite(audit, file.path(OUT, "GxStage_feature_pairing_QC.csv"))
if (length(feature_pairs)) {
  paired <- rbindlist(feature_pairs, fill = TRUE)
  fwrite(paired, file.path(OUT, "GxStage_paired_contrasts.csv"))
}
fwrite(data.table(
  item = c("young_mature_datasets", "shared_accession_matching",
           "species_exclusions", "lost_samples", "model_status"),
  value = c("3 paired datasets", "by Taxa IDs", paste(EXCLUDE_GBS, collapse = ";"),
            paste(LOST_GBS, collapse = ";"),
            "AUDIT ONLY: no GWAS model fitted")
), file.path(OUT, "GxStage_run_summary.csv"))

message("Audit complete. Output: ", OUT)
message("This script performs phenotype pairing/QC only; no genotype data or GWAS model is used.")
