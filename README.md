# Lettuce Metabolomics GWAS Analysis Scripts

This repository contains three R workflows used in the lettuce metabolomics/GWAS project. The workflows are related but do not all perform the same task:

1. **Binary occurrence analysis** summarizes significant FarmCPU associations by metabolite and 10-Mb genomic bin for each of six metabolomics datasets.
2. **Master BIN extraction** combines the six binary-occurrence summaries with the corresponding FarmCPU results and extracts significant SNPs from six predefined target BINs.
3. **GxStage paired phenotype audit** matches Young and Mature phenotype records by accession and produces paired phenotype/QC tables. It is an audit and data-preparation script only; it does not fit a GWAS model.

## Repository structure

```text
lettuce-metabolomics-GWAS/
├── README.md
├── 01_Binary_Occurrence/
│   ├── README.md
│   └── BinaryOcc_perTraitBin_GAPIT.R
├── 02_Master_BIN_Extractor/
│   ├── README.md
│   └── BIN_Extractor_v16.1.R
└── 03_GxStage_Phenotype_Audit/
    ├── README.md
    └── GxStage_paired_phenotype_audit.R
```

## Analysis order

For the target-BIN extraction workflow, run **01_Binary_Occurrence** once in each of the six dataset directories. This creates six files in `MAF_0.05_GWAS/Results_BinaryOccurrence/`. Then run **02_Master_BIN_Extractor** once with `LETTUCE_GWAS_ROOT` pointing to the `MAF_0.05_GWAS` directory.

The paired phenotype audit in **03_GxStage_Phenotype_Audit** is a separate workflow. It can be run independently and uses the Young/Mature `.phe` files.

## Software requirements

- R (the scripts were prepared for use in the project's HPCC/R environment; record the exact R version used for the final analysis).
- R packages:
  - `data.table` (all three scripts)
  - `progress` (Master BIN Extractor only)

Install missing packages in R with:

```r
install.packages(c("data.table", "progress"))
```


### External software and dependencies

- GAPIT (Genome Association and Prediction Integrated Tool): Used for genome-wide association analysis with the FarmCPU method. GAPIT is publicly available and is not included in this repository.

  Official repository: https://github.com/jiabowang/GAPIT

- R package dependencies: `data.table` and `progress`.


## Input data and reproducibility

The scripts expect the project directory structure and input file names documented in the README inside each workflow folder. They do not include the genotype, phenotype, association, or annotation data. Large/private project data should not be committed to a public GitHub repository.

The target-BIN extraction workflow uses FarmCPU association files from the MAF 0.05 GWAS dataset. The Master script additionally applies `MAF >= 0.05` and `P.value <= 1e-5` when extracting SNPs. Binary occurrence summaries use `P.value < 1e-5`; when an input association file contains a MAF column, the script also applies `MAF >= 0.05`. If the MAF column is absent in the binary-occurrence input, the file is assumed to have come from the upstream MAF 0.05 GWAS run.

## Important interpretation note

The GxStage script currently performs phenotype pairing, missing-sample handling, and QC only. It does not use genotype/PCA files and does not estimate a genotype-by-stage interaction or perform association testing. Do not describe its outputs as GWAS results.

## Execution validation

These files have been reviewed and updated for consistency, including matching binary-occurrence output names to the Master BIN Extractor inputs. They have **not been executed on the target HPCC environment as part of this packaging step**. Before using the outputs in a manuscript or public release, run each workflow on the intended data, inspect the logs and output row counts, and record the R/package versions and input-data release.

## Suggested citation

If these scripts support a publication, cite the associated manuscript and provide the repository release/tag or commit hash used to generate the reported results. Add a software license and contributor information according to the project team's preferences before making the repository public.
