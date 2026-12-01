# Binary Occurrence Analysis

## Purpose

This script summarizes significant GAPIT FarmCPU SNP associations as binary metabolite-by-genomic-bin observations. Each retained row represents a metabolite (`trait`) observed in a chromosome/bin combination, with `present = 1`.

## Script

`BinaryOcc_perTraitBin_GAPIT.R`

## Inputs

Run the script with the working directory set to **one** of the six MAF 0.05 dataset folders under `MAF_0.05_GWAS`:

- `Normalized_values_EPW_EPY_3_anthocyanidins_Mature_MAF05`
- `Normalized_values_EPT_EPV_3_anthocyanidins_Young_MAF05`
- `Normalized_values_ETK_EWU_89_Phytohormones_Mature_MAF05`
- `Normalized_values_EPZ_ETJ_89_Phytohormones_Young_MAF05`
- `Normalized_values_Targeted_BUL_EPR_1905_whole_head_maturity_Mature_MAF05`
- `Normalized_values_Targeted_E_BUK_1905_baby-leaf-Young_MAF05`

The folder must contain FarmCPU result files matching:

`GAPIT.Association.GWAS_Results.FarmCPU.<trait>(NYC).csv`

or

`GAPIT.Association.GWAS_Results.FarmCPU.<trait>(Kansas).csv`

If both NYC and Kansas files exist for a trait, NYC is selected.

The annotation CSV is expected to have metabolite IDs in row 1, Class I in row 8, Class II in row 9, with the first four columns excluded. By default, the script looks for `Lettuce_3994_metabolite_annotation.csv` in the working directory. Set `LETTUCE_ANNOTATION_FILE` to its full path if it is stored elsewhere.

## Parameters

- P-value threshold: `P.value < 1e-5`.
- Genomic bin size: 10,000,000 bp (10 Mb).
- MAF threshold: 0.05 when a MAF column is present in the association file. Otherwise, the input is assumed to be from the upstream MAF 0.05 GWAS run.
- Binary presence value: `present = 1`.

## Run

From the dataset folder, set the annotation path if needed and run:

```bash
export LETTUCE_ANNOTATION_FILE="/path/to/Lettuce_3994_metabolite_annotation.csv"
Rscript /path/to/BinaryOcc_perTraitBin_GAPIT.R
```

Run once from each of the six dataset folders. The script identifies the dataset type and developmental stage from the folder name.

## Output

The script creates `Results_BinaryOccurrence` one level above the current dataset folder and writes one of these files:

- `BinaryOcc_Anthocyanidins_Mature_MAF05.csv`
- `BinaryOcc_Anthocyanidins_Young_MAF05.csv`
- `BinaryOcc_Phytohormones_Mature_MAF05.csv`
- `BinaryOcc_Phytohormones_Young_MAF05.csv`
- `BinaryOcc_WidelyTargeted_Mature_MAF05.csv`
- `BinaryOcc_WidelyTargeted_Young_MAF05.csv`

Columns: `trait`, `classI`, `classII`, `chr`, `bin_index`, `present`.

These six files are the inputs expected by the Master BIN Extractor.

## Checks

- Confirm the correct dataset folder is the current working directory before running.
- Confirm the expected FarmCPU files are present.
- Check the output filename reflects the intended dataset and stage.
- Review the number of unique traits and output rows printed at completion.
- A clear error is raised if no files are found or no SNPs pass the filters.
