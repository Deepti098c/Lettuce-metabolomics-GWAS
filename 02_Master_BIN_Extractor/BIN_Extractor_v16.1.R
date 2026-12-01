###############################################################
##
## BIN_Extractor_v16.1.R
##
## PART 1 : Initialization
## Configuration
## Logging
## Helper functions
##
###############################################################

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(progress)
})

###############################################################
## USER SETTINGS
###############################################################

ROOT_DIR <- Sys.getenv("LETTUCE_GWAS_ROOT", unset = "path/to/MAF_0.05_GWAS")
if (!dir.exists(ROOT_DIR)) {
    stop("Set LETTUCE_GWAS_ROOT to the directory containing the MAF_0.05_GWAS input data. Current value: ", ROOT_DIR)
}

RESULT_DIR <- file.path(ROOT_DIR, "Ivan_BIN_results")
dir.create(RESULT_DIR,
           recursive = TRUE,
           showWarnings = FALSE)

BINARY_OCC_DIR <- file.path(ROOT_DIR, "Results_BinaryOccurrence")

LOG_FILE <- file.path(
    RESULT_DIR,
    "BIN_Extractor_v16.1.log"
)

###############################################################
## Locate annotation table automatically
###############################################################

ann_files <- list.files(
    path = ROOT_DIR,
    pattern = "^Metabolite_Annotation_Table\\.csv$",
    recursive = TRUE,
    full.names = TRUE
)

if(length(ann_files) != 1){

    stop(
        sprintf(
            "Expected exactly one annotation file. Found %d",
            length(ann_files)
        )
    )

}

ANNOTATION_FILE <- ann_files[1]

###############################################################
## Ivan target BINs
###############################################################

TARGET_REGIONS <- data.table(

    chr = c(
        1L,
        2L,
        2L,
        4L,
        4L,
        7L
    ),

    bin_index = c(
        4L,
        1L,
        7L,
        5L,
        18L,
        17L
    ),

    Ivan_BIN = c(
        "1.04",
        "2.01",
        "2.07",
        "4.05",
        "4.18",
        "7.17"
    )

)

###############################################################
## Parameters
###############################################################

P_THRESHOLD  <- 1e-5
MAF_THRESHOLD <- 0.05
BIN_SIZE <- 10000000L

###############################################################
## Logging
###############################################################

if(file.exists(LOG_FILE))
    file.remove(LOG_FILE)

log_message <- function(...){

    txt <- paste(...)

    line <- paste0(
        format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        " : ",
        txt
    )

    cat(
        line,
        "\n",
        file = LOG_FILE,
        append = TRUE
    )

    cat(txt,"\n")

}

###############################################################
## Helper functions
###############################################################

detect_tissue <- function(folder){

    folder <- basename(folder)

    if(grepl("Young",folder,ignore.case=TRUE))
        return("Young")

    if(grepl("Mature",folder,ignore.case=TRUE))
        return("Mature")

    return(NA_character_)

}

detect_dataset <- function(folder){

    folder <- basename(folder)

    if(grepl("Widely|Targeted_BUL|Targeted_E_BUK",
             folder,
             ignore.case=TRUE))
        return("Widely-targeted metabolites")

    if(grepl("Anthocyanidin",
             folder,
             ignore.case=TRUE))
        return("Anthocyanidins")

    if(grepl("Phytohormone",
             folder,
             ignore.case=TRUE))
        return("Phytohormones")

    if(grepl("Pheno",
             folder,
             ignore.case=TRUE))
        return("Phenotype")

    return("Unknown")

}

###############################################################
## Always prefer NYC over Kansas
###############################################################

find_farmcpu_file <- function(folder, trait){

    files <- list.files(
        path = folder,
        recursive = TRUE,
        full.names = TRUE,
        pattern = "GAPIT\\.Association\\.GWAS_Results\\.FarmCPU\\..*\\((NYC|Kansas)\\)\\.csv$"
    )

    # Match the trait as literal text so punctuation in metabolite IDs is safe.
    expected_prefix <- paste0("GAPIT.Association.GWAS_Results.FarmCPU.", trait, "(")
    files <- files[startsWith(basename(files), expected_prefix)]

    if (!length(files)) return(NA_character_)

    nyc <- grep("\\(NYC\\)\\.csv$", files, value = TRUE)
    if (length(nyc)) return(nyc[1])

    files[1]
}

###############################################################
## Read annotation
###############################################################

read_annotation <- function(file){

    anno <- fread(file)

    required <- c(
        "Metabolite_ID",
        "Compound",
        "Class_I",
        "Class_II"
    )

    miss <- setdiff(
        required,
        names(anno)
    )

    if(length(miss)){

        stop(
            paste(
                "Missing annotation columns:",
                paste(miss,collapse=", ")
            )
        )

    }

    anno

}

###############################################################
## Start log
###############################################################

log_message("===================================================")
log_message("BIN_Extractor_v16.1")
log_message("Pipeline started")
log_message("ROOT_DIR :",ROOT_DIR)
log_message("Annotation :",ANNOTATION_FILE)
log_message("Results :",RESULT_DIR)
log_message("===================================================")

print(TARGET_REGIONS)

###############################################################
##
## PART 2
##
## Discover datasets
## Build dataset metadata
##
###############################################################

log_message("")
log_message("========== PART 2 ==========")
log_message("Scanning datasets...")

###############################################################
## Locate binary occurrence summary files
###############################################################

BINARY_OCC_MAP <- data.table(

    BinaryOcc_File = c(

        "BinaryOcc_Anthocyanidins_Mature_MAF05.csv",

        "BinaryOcc_Anthocyanidins_Young_MAF05.csv",

        "BinaryOcc_Phytohormones_Mature_MAF05.csv",

        "BinaryOcc_Phytohormones_Young_MAF05.csv",

        "BinaryOcc_WidelyTargeted_Mature_MAF05.csv",

        "BinaryOcc_WidelyTargeted_Young_MAF05.csv"

    ),

    Dataset_Folder = c(

        "Normalized_values_EPW_EPY_3_anthocyanidins_Mature_MAF05",

        "Normalized_values_EPT_EPV_3_anthocyanidins_Young_MAF05",

        "Normalized_values_ETK_EWU_89_Phytohormones_Mature_MAF05",

        "Normalized_values_EPZ_ETJ_89_Phytohormones_Young_MAF05",

        "Normalized_values_Targeted_BUL_EPR_1905_whole_head_maturity_Mature_MAF05",

        "Normalized_values_Targeted_E_BUK_1905_baby-leaf-Young_MAF05"

    )

)

###############################################################
## Build dataset table
###############################################################

dataset_info <- copy(BINARY_OCC_MAP)

dataset_info[, BinaryOcc_Path :=
    file.path(
        BINARY_OCC_DIR,
        BinaryOcc_File
    )
]

dataset_info[, Dataset_Path :=
    file.path(
        ROOT_DIR,
        Dataset_Folder
    )
]

###############################################################
## Verify files exist
###############################################################

dataset_info[, BinaryOcc_OK :=
    file.exists(BinaryOcc_Path)
]

dataset_info[, Dataset_OK :=
    dir.exists(Dataset_Path)
]

if(any(!dataset_info$BinaryOcc_OK)){

    print(
        dataset_info[!BinaryOcc_OK]
    )

    stop(
        "One or more binary occurrence summary files are missing from Results_BinaryOccurrence."
    )

}

if(any(!dataset_info$Dataset_OK)){

    print(
        dataset_info[!Dataset_OK]
    )

    stop(
        "One or more dataset folders are missing."
    )

}

###############################################################
## Tissue
###############################################################

dataset_info[, Tissue :=
    fifelse(
        grepl("Young",Dataset_Folder,ignore.case=TRUE),
        "Young",
        "Mature"
    )
]

###############################################################
## Dataset type
###############################################################

dataset_info[, Dataset_Type := fifelse(

    grepl("WidelyTargeted",
          BinaryOcc_File,
          ignore.case=TRUE),

    "Widely-targeted metabolites",

    fifelse(

        grepl("Anthocyanidins",
              BinaryOcc_File,
              ignore.case=TRUE),

        "Anthocyanidins",

        "Phytohormones"

    )

)]

###############################################################
## Count FarmCPU files
###############################################################

dataset_info[, FarmCPU_Count :=

    vapply(

        Dataset_Path,

        function(xx){

            length(

                list.files(

                    xx,

                    recursive=TRUE,

                    pattern="GAPIT\\.Association\\.GWAS_Results\\.FarmCPU.*\\.csv$",

                    full.names=TRUE

                )

            )

        },

        integer(1)

    )

]

###############################################################
## QC
###############################################################

if(any(dataset_info$FarmCPU_Count==0)){

    print(

        dataset_info[
            FarmCPU_Count==0
        ]

    )

    stop(

        "FarmCPU files were not found."

    )

}

###############################################################
## Save metadata
###############################################################

fwrite(

    dataset_info,

    file.path(

        RESULT_DIR,

        "Dataset_Metadata.csv"

    )

)

###############################################################
## Log summary
###############################################################

log_message(

    paste(

        "Datasets detected:",

        nrow(dataset_info)

    )

)

log_message(

    paste(

        "FarmCPU files:",

        sum(dataset_info$FarmCPU_Count)

    )

)

print(dataset_info)

log_message("PART 2 COMPLETED")
###############################################################
##
## PART 3
##
## Extract candidate traits from Ivan BINs
##
###############################################################

log_message("")
log_message("========== PART 3 ==========")
log_message("Searching for Ivan target BINs...")

candidate_list <- list()

###############################################################
## Loop over datasets
###############################################################

for(i in seq_len(nrow(dataset_info))){

    info <- dataset_info[i]

    log_message(
        paste(
            "Processing:",
            basename(info$Dataset_Folder)
        )
    )

    ###########################################################
    ## Read binary occurrence summary
    ###########################################################

    opt <- fread(info$BinaryOcc_Path)

    log_message(
        paste("Columns:", paste(names(opt), collapse=", "))
    )

    chr_col <- intersect(names(opt), c("chr","Chr","CHR"))
    if(length(chr_col)==0)
        stop(paste("No chromosome column found in:", info$BinaryOcc_Path))
    if(chr_col[1] != "chr")
        setnames(opt, chr_col[1], "chr")

    bin_col <- intersect(names(opt), c("bin_index","BIN_INDEX","Bin_Index"))
    if(length(bin_col)==0)
        stop(paste("No bin_index column found in:", info$BinaryOcc_Path))
    if(bin_col[1] != "bin_index")
        setnames(opt, bin_col[1], "bin_index")

    opt[, chr := as.integer(chr)]
    opt[, bin_index := as.integer(bin_index)]

    ###########################################################
    ## Keep only Ivan BINs
    ###########################################################

    hits <- merge(

        opt,

        TARGET_REGIONS,

        by = c("chr","bin_index"),

        allow.cartesian = TRUE

    )

    if(nrow(hits)==0){

        log_message("   No Ivan BINs found.")

        next

    }

    ###########################################################
    ## Remove duplicate traits
    ###########################################################

    hits <- unique(

        hits,

        by = c(

            "trait",

            "Ivan_BIN"

        )

    )

    ###########################################################
    ## Add dataset metadata
    ###########################################################

    hits[, Dataset_Path := info$Dataset_Path]

    hits[, Dataset_Type := info$Dataset_Type]

    hits[, Tissue := info$Tissue]

    ###########################################################
    ## Locate FarmCPU files
    ###########################################################

    hits[, FarmCPU_File :=

        vapply(

            trait,

            function(x)

                find_farmcpu_file(

                    info$Dataset_Path,

                    x

                ),

            character(1)

        )

    ]

    ###########################################################
    ## Remove traits without GWAS
    ###########################################################

    hits <- hits[
        !is.na(FarmCPU_File)
    ]

    if(nrow(hits)==0){

        log_message(
            "   No FarmCPU files."
        )

        next

    }

    ###########################################################
    ## Store
    ###########################################################

    candidate_list[[

        length(candidate_list)+1

    ]] <- hits

}

###############################################################
## Combine
###############################################################

if (!length(candidate_list)) {
    stop("No candidate traits were detected in the six binary occurrence summaries.")
}

candidate_traits <- rbindlist(candidate_list, fill = TRUE)

###############################################################
## QC
###############################################################

if(nrow(candidate_traits)==0){

    stop(

        "No candidate traits were detected."

    )

}

candidate_traits <-

    unique(

        candidate_traits,

        by = c(

            "trait",

            "Ivan_BIN",

            "Dataset_Path"

        )

    )

###############################################################
## Save intermediate table
###############################################################

fwrite(

    candidate_traits,

    file.path(

        RESULT_DIR,

        "Candidate_Traits.csv"

    )

)

###############################################################
## Summary
###############################################################

log_message(

    paste(

        "Candidate traits:",

        nrow(candidate_traits)

    )

)

log_message(

    paste(

        "Unique metabolites:",

        length(

            unique(

                candidate_traits$trait

            )

        )

    )

)

print(

    candidate_traits[

        ,

        .(

            trait,

            Ivan_BIN,

            Dataset_Type,

            Tissue

        )

    ]

)

log_message("PART 3 COMPLETED")
###############################################################
##
## PART 4
##
## Extract SNPs from FarmCPU
##
###############################################################

log_message("")
log_message("========== PART 4 ==========")
log_message("Extracting significant SNPs...")

###############################################################
## Read annotation
###############################################################

annotation <- read_annotation(ANNOTATION_FILE)
setnames(annotation, "Metabolite_ID", "trait")

###############################################################
## Final results
###############################################################

final_results <- list()

###############################################################
## Loop through candidate traits
###############################################################

pb <- progress_bar$new(
    total=nrow(candidate_traits),
    format="[:bar] :current/:total :percent eta::eta"
)

for(i in seq_len(nrow(candidate_traits))){

    pb$tick()

    tr <- candidate_traits[i]

    log_message(
        paste(
            "Trait:",
            tr$trait,
            "| BIN:",
            tr$Ivan_BIN
        )
    )

    ###########################################################
    ## Read FarmCPU
    ###########################################################

    gwas <- tryCatch(

        fread(tr$FarmCPU_File),

        error=function(e){

            log_message("Cannot read:",tr$FarmCPU_File)

            return(NULL)

        }

    )

    if(is.null(gwas))
        next

    ###########################################################
    ## Standardize column names
    ###########################################################

    if("Chr" %in% names(gwas))
        setnames(gwas,"Chr","CHROM")

    if("Pos" %in% names(gwas))
        setnames(gwas,"Pos","POS")

    if("P.value" %in% names(gwas))
        setnames(gwas,"P.value","Pvalue")

    if("effect" %in% names(gwas))
        setnames(gwas,"effect","Effect")

    ###########################################################
    ## Check required columns
    ###########################################################

    req <- c(
        "SNP",
        "CHROM",
        "POS",
        "Pvalue",
        "MAF",
        "Effect"
    )

    miss <- setdiff(req,names(gwas))

    if(length(miss)){

        log_message(
            paste(
                "Missing columns:",
                paste(miss,collapse=",")
            )
        )

        next

    }

    ###########################################################
    ## Numeric
    ###########################################################

    gwas[,CHROM:=as.integer(CHROM)]
    gwas[,POS:=as.numeric(POS)]
    gwas[,Pvalue:=as.numeric(Pvalue)]
    gwas[,MAF:=as.numeric(MAF)]

    if("Effect" %in% names(gwas))
        gwas[,Effect:=as.numeric(Effect)]

    ###########################################################
    ## Calculate BIN
    ###########################################################

    gwas[,bin_index:=floor(POS/BIN_SIZE)+1L]

    ###########################################################
    ## Ivan BIN only
    ###########################################################

    gwas <- gwas[
        CHROM==tr$chr &
        bin_index==tr$bin_index
    ]

    ###########################################################
    ## Significant SNPs only
    ###########################################################

    gwas <- gwas[
        is.finite(Pvalue) & Pvalue <= P_THRESHOLD &
        is.finite(MAF) & MAF >= MAF_THRESHOLD
    ]

    if(nrow(gwas)==0)
        next

    ###########################################################
    ## LOD
    ###########################################################

    gwas[,LOD:=-log10(pmax(Pvalue, .Machine$double.xmin))]

    ###########################################################
    ## Metadata
    ###########################################################

    gwas[,Trait:=tr$trait]

    gwas[,Dataset_Type:=tr$Dataset_Type]

    gwas[,Tissue:=tr$Tissue]

    gwas[,Ivan_BIN:=tr$Ivan_BIN]

    ###########################################################
    ## Merge annotation
    ###########################################################

    tmp <- merge(

        gwas,

        annotation,

        by.x="Trait",

        by.y="trait",

        all.x=TRUE

    )

    ###########################################################
    ## Keep columns
    ###########################################################

    keep <- c(

        "Trait",

        "Compound",

        "Class_I",

        "Class_II",

        "Dataset_Type",

        "Tissue",

        "Ivan_BIN",

        "SNP",

        "CHROM",

        "POS",

        "REF",

        "ALT",

        "MAF",

        "Effect",

        "SE",

        "Pvalue",

        "LOD"

    )

    keep <- keep[
        keep %in% names(tmp)
    ]

    final_results[[

        length(final_results)+1

    ]] <- tmp[,..keep]

}

###############################################################
## Combine
###############################################################

if (!length(final_results)) {
    stop("No SNPs passed the BIN, P-value, and MAF filters; no final table was written.")
}

FINAL <- rbindlist(final_results, fill = TRUE)

###############################################################
## Remove duplicates
###############################################################

FINAL <- unique(

    FINAL,

    by=c(

        "Trait",

        "SNP",

        "Ivan_BIN"

    )

)

###############################################################
## Sort
###############################################################

setorder(

    FINAL,

    Ivan_BIN,

    Trait,

    Pvalue

)

###############################################################
## Save
###############################################################

outfile <- file.path(

    RESULT_DIR,

    "Ivan_Target_BINs_Final.csv"

)

fwrite(

    FINAL,

    outfile

)

###############################################################
## Summary
###############################################################

log_message(

    paste(

        "Total SNPs:",

        nrow(FINAL)

    )

)

log_message(

    paste(

        "Traits:",

        uniqueN(FINAL$Trait)

    )

)

log_message(

    paste(

        "Output:",

        outfile

    )

)

log_message("PART 4 COMPLETED")
