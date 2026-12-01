# Lettuce Metabolomics GWAS and Co-abundance Network Analysis

This repository contains three R workflows and one Python workflow
developed for the lettuce metabolomics project. Together, these
workflows support genomic association summaries, target-BIN extraction,
paired phenotype auditing, and metabolite co-abundance network analysis.

## Workflows

1.  **Binary occurrence analysis (`01_Binary_Occurrence`)**\
    Summarizes significant FarmCPU associations by metabolite and 10-Mb
    genomic bin for each of six metabolomics datasets.

2.  **Master BIN extraction (`02_Master_BIN_Extractor`)**\
    Combines the six binary-occurrence summaries with the corresponding
    FarmCPU results and extracts significant SNPs from six predefined
    target BINs.

3.  **GxStage paired phenotype audit (`03_GxStage_Phenotype_Audit`)**\
    Matches Young and Mature phenotype records by accession and produces
    paired phenotype and quality-control (QC) tables. This is an audit
    and data-preparation workflow only; it does not fit a GWAS model.

4.  **Co-abundance network analysis (`04_Coabundance_Network`)**\
    A Python workflow for Young- and Mature-stage metabolite
    co-abundance network analysis and comparative core-periphery
    visualizations. See the workflow-specific README for the precise
    method, input format, and execution instructions.

## Repository structure

``` text
lettuce-metabolomics-GWAS/
├── README.md
├── 01_Binary_Occurrence/
│   ├── README.md
│   └── BinaryOcc_perTraitBin_GAPIT.R
├── 02_Master_BIN_Extractor/
│   ├── README.md
│   └── BIN_Extractor_v16.1.R
├── 03_GxStage_Phenotype_Audit/
│   ├── README.md
│   └── GxStage_paired_phenotype_audit.R
└── 04_Coabundance_Network/
    ├── README.md
    ├── coabundance_network.py
    ├── requirements.txt
    ├── LICENSE
    ├── example_young.csv
    └── example_mature.csv
```

## Analysis order

### Target-BIN extraction workflow

1.  Run `01_Binary_Occurrence` once in each of the six dataset
    directories. This creates six binary-occurrence summary files in
    `MAF_0.05_GWAS/Results_BinaryOccurrence/`.
2.  Run `02_Master_BIN_Extractor` once, with `LETTUCE_GWAS_ROOT`
    pointing to the `MAF_0.05_GWAS` directory.

Refer to the README files in the respective workflow folders for
required inputs, directory layouts, parameters, and outputs.

### Paired phenotype audit

`03_GxStage_Phenotype_Audit` is a separate workflow. It can be run
independently and uses the Young- and Mature-stage `.phe` files. Consult
its folder-specific README for setup and execution details.

### Co-abundance network analysis

`04_Coabundance_Network` is a separate Python workflow. Consult its
folder-specific README for the required input format and execution
instructions. The included `example_young.csv` and `example_mature.csv`
files are example inputs; they are not the complete project dataset.

## Software requirements

### R workflows

-   R. The scripts were prepared for use in the project's HPCC/R
    environment. Record the exact R version used for each analysis.
-   R packages:
    -   `data.table` (all three R scripts)
    -   `progress` (Master BIN Extractor only)

Install the required R packages with:

``` r
install.packages(c("data.table", "progress"))
```

### Python workflow

-   Python.
-   The Python packages listed in
    `04_Coabundance_Network/requirements.txt`.

Install the Python dependencies from the repository root with:

``` bash
pip install -r 04_Coabundance_Network/requirements.txt
```

### External software: GAPIT

GAPIT (Genome Association and Prediction Integrated Tool) was used for
genome-wide association analysis with the FarmCPU method. GAPIT is
publicly available and its source code is not included in this
repository. The repository contains downstream scripts that work with
FarmCPU association results.

Official GAPIT repository: <https://github.com/jiabowang/GAPIT>

## Input data and reproducibility

The workflows expect the project directory structure and input file
names documented in the README inside each workflow folder. This
repository does not include the full genotype, phenotype, association,
or metabolite-annotation datasets. Large or private project data should
not be committed to a public GitHub repository.

The target-BIN extraction workflow uses FarmCPU association files from
the MAF 0.05 GWAS dataset. The Master script additionally applies
`MAF >= 0.05` and `P.value <= 1e-5` when extracting SNPs.
Binary-occurrence summaries use `P.value < 1e-5`; when an input
association file contains a MAF column, the script also applies
`MAF >= 0.05`. If the MAF column is absent in the binary-occurrence
input, the file is assumed to have come from the upstream MAF 0.05 GWAS
run.

## Important interpretation note

The GxStage script performs phenotype pairing, missing-sample handling,
and QC only. It does not use genotype/PCA files and does not estimate a
genotype-by-stage interaction or perform association testing. Its
outputs should not be described as GWAS results.

## Execution validation

The R workflows and Python workflow should be run in their intended
environments using the documented input data and dependencies before
their outputs are used in a manuscript or formal release. For
reproducibility, inspect the logs and output files, record the software
and package versions, and document the input-data release.

The packaged scripts should be checked against the versions used to
generate the original project results. A successful upload to GitHub
does not by itself establish that the uploaded copies have been
runtime-tested.

## Suggested citation and attribution

If these workflows support a publication, cite the associated manuscript
and provide the repository release/tag or commit hash used to generate
the reported results.

