#!/usr/bin/env Rscript
# Binary occurrence summary by metabolite, chromosome, and 10-Mb genomic bin.
# Run from one MAF 0.05 dataset directory containing GAPIT FarmCPU result files.

suppressPackageStartupMessages({
  library(data.table)
})

# ---------------- USER SETTINGS ----------------
P_THRESHOLD <- 1e-5
MAF_THRESHOLD <- 0.05
BIN_SIZE <- 10000000L

ANNOTATION_FILE <- Sys.getenv(
  "LETTUCE_ANNOTATION_FILE",
  unset = "Lettuce_3994_metabolite_annotation.csv"
)

if (!file.exists(ANNOTATION_FILE)) {
  stop(
    "Annotation file not found: ", ANNOTATION_FILE,
    ". Set LETTUCE_ANNOTATION_FILE to its full path or place it in the working directory."
  )
}

# The annotation workbook is expected as a CSV with metabolite IDs in row 1,
# Class I in row 8, Class II in row 9, and the first four columns excluded.
ann <- read.csv(
  ANNOTATION_FILE,
  header = FALSE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
if (nrow(ann) < 9L || ncol(ann) < 5L) {
  stop("Annotation CSV does not have the expected minimum of 9 rows and 5 columns.")
}

annot <- data.table(
  trait = as.character(unlist(ann[1, -(1:4), drop = TRUE])),
  classI = as.character(unlist(ann[8, -(1:4), drop = TRUE])),
  classII = as.character(unlist(ann[9, -(1:4), drop = TRUE]))
)
annot <- annot[!is.na(trait) & nzchar(trait)]

# Infer dataset class and developmental stage from the current dataset folder.
working_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
folder <- basename(working_dir)
folder_lower <- tolower(folder)

if (grepl("anthocyanidin", folder_lower)) {
  dataset_label <- "Anthocyanidins"
} else if (grepl("phytohormone", folder_lower)) {
  dataset_label <- "Phytohormones"
} else if (grepl("targeted_bul|targeted_e_buk|1905", folder_lower)) {
  dataset_label <- "WidelyTargeted"
} else {
  stop(
    "Cannot identify dataset type from working directory name: ", folder,
    ". Run this script from one of the six documented Young/Mature dataset folders."
  )
}

if (grepl("young", folder_lower)) {
  stage <- "Young"
} else if (grepl("mature", folder_lower)) {
  stage <- "Mature"
} else {
  stop("Cannot identify Young or Mature stage from working directory name: ", folder)
}

output_name <- paste0("BinaryOcc_", dataset_label, "_", stage, "_MAF05.csv")
output_dir <- file.path(dirname(working_dir), "Results_BinaryOccurrence")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Find FarmCPU result files. NYC is preferred over Kansas when both exist.
files <- list.files(
  path = working_dir,
  recursive = TRUE,
  full.names = TRUE,
  pattern = "GAPIT\\.Association\\.GWAS_Results\\.FarmCPU\\..*\\((NYC|Kansas)\\)\\.csv$"
)
if (!length(files)) {
  stop("No GAPIT FarmCPU association files were found under: ", working_dir)
}

file_bases <- sub("\\((NYC|Kansas)\\)\\.csv$", "", files)
keep <- rep(TRUE, length(files))
for (base in unique(file_bases)) {
  idx <- which(file_bases == base)
  if (length(idx) > 1L) {
    nyc_idx <- grep("\\(NYC\\)\\.csv$", files[idx])
    if (length(nyc_idx) == 1L) {
      keep[idx] <- FALSE
      keep[idx[nyc_idx]] <- TRUE
    }
  }
}
files <- files[keep]

message("Dataset folder: ", folder)
message("Dataset label: ", dataset_label, " / ", stage)
message("FarmCPU files selected: ", length(files))
message("P-value threshold: ", P_THRESHOLD)
message("MAF threshold: ", MAF_THRESHOLD,
        " (applied here when a MAF column is present; otherwise input must already be MAF-filtered)")

results <- vector("list", length(files))
result_count <- 0L

for (file in files) {
  file_name <- basename(file)
  trait <- sub("^GAPIT\\.Association\\.GWAS_Results\\.FarmCPU\\.", "", file_name)
  trait <- sub("\\((NYC|Kansas)\\)\\.csv$", "", trait)

  dat <- tryCatch(
    fread(file),
    error = function(e) stop("Could not read ", file, ": ", conditionMessage(e))
  )

  required <- c("Chr", "Pos", "P.value")
  missing_cols <- setdiff(required, names(dat))
  if (length(missing_cols)) {
    stop("Missing required column(s) in ", file, ": ", paste(missing_cols, collapse = ", "))
  }

  dat[, Chr := suppressWarnings(as.integer(Chr))]
  dat[, Pos := suppressWarnings(as.numeric(Pos))]
  dat[, P.value := suppressWarnings(as.numeric(P.value))]
  dat <- dat[is.finite(Chr) & is.finite(Pos) & is.finite(P.value)]

  # FarmCPU files are expected to come from the MAF >= 0.05 GWAS run.
  # If a MAF column is present, enforce the threshold again for reproducibility.
  maf_col <- intersect(c("MAF", "maf", "Maf"), names(dat))
  if (length(maf_col)) {
    dat[, MAF_check := suppressWarnings(as.numeric(get(maf_col[1])))]
    dat <- dat[is.finite(MAF_check) & MAF_check >= MAF_THRESHOLD]
  }

  dat <- dat[P.value < P_THRESHOLD]
  if (!nrow(dat)) next

  dat[, bin_index := as.integer(floor(Pos / BIN_SIZE) + 1L)]
  dat[, trait := trait]

  ann_row <- annot[match(trait, annot$trait)]
  dat[, classI := if (nrow(ann_row) && !is.na(ann_row$classI[1])) ann_row$classI[1] else "Unknown"]
  dat[, classII := if (nrow(ann_row) && !is.na(ann_row$classII[1])) ann_row$classII[1] else "Unknown"]

  result_count <- result_count + 1L
  results[[result_count]] <- unique(
    dat[, .(trait, classI, classII, chr = Chr, bin_index)]
  )
}

if (!result_count) {
  stop(
    "No SNPs passed P < ", P_THRESHOLD,
    " (and MAF >= ", MAF_THRESHOLD, " where MAF was available). No output was written."
  )
}

out <- unique(rbindlist(results[seq_len(result_count)], use.names = TRUE, fill = TRUE))
out[, present := 1L]

output_file <- file.path(output_dir, output_name)
fwrite(out, output_file)

message("Binary occurrence output: ", output_file)
message("Unique trait/bin rows: ", nrow(out))
message("Unique metabolites: ", uniqueN(out$trait))
