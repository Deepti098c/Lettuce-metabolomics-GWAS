# Lettuce Metabolomics GWAS and Network Analysis Workflows

This repository brings together five computational workflows used in the
lettuce metabolomics project: three R workflows and two Python
workflows. They support FarmCPU association summaries, target genomic
BIN extraction, paired phenotype auditing, metabolite co-abundance
network analysis, and QTL/mQTL hotspot significance assessment.

## Workflows

1.  **Binary occurrence analysis (`01_Binary_Occurrence`) --- R**\
    Summarizes significant FarmCPU associations by metabolite and 10-Mb
    genomic BIN for each of six metabolomics datasets.

2.  **Master BIN extraction (`02_Master_BIN_Extractor`) --- R**\
    Combines the six binary-occurrence summaries with the corresponding
    FarmCPU results and extracts significant SNPs from six predefined
    target BINs.

3.  **GxStage paired phenotype audit (`03_GxStage_Phenotype_Audit`) ---
    R**\
    Matches Young and Mature phenotype records by accession and produces
    paired phenotype and quality-control (QC) tables. This workflow
    performs phenotype pairing and auditing; it does not fit a GWAS
    model or estimate a genotype-by-stage association.

4.  **Co-abundance network analysis (`04_Coabundance Network`) ---
    Python**\
    Constructs stage-specific metabolite co-abundance networks for Young
    and Mature samples and generates comparative core-periphery
    visualizations. See the workflow-specific README for the method,
    input format, dependencies, and execution instructions.

5.  **QTL/mQTL hotspot permutation analysis
    (`05_Hotspot_Permutation_Analysis`) --- Python**\
    Estimates genome-wide significance thresholds and expected
    background distributions for QTL/mQTL hotspot detection across
    genomic bins. The script supports wide- and long-format CSV inputs
    and evaluates matrix-constrained permutation, unconstrained
    shuffling, and a theoretical Poisson approach. Matrix-constrained
    permutation is identified in the workflow documentation as the
    recommended approach.

## Repository structure

The repository is organized as follows. The folder names shown below
should match the names used in the GitHub repository.

``` text
Lettuce-metabolomics-GWAS/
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
├── 04_Coabundance Network/
│   ├── README.md
│   ├── coabundance_network.py
│   ├── requirements.txt
│   ├── LICENSE
│   ├── example_young.csv
│   └── example_mature.csv
└── 05_Hotspot_Permutation_Analysis/
    ├── README.md
    ├── hotspot_permutation.py
    ├── requirements.txt
    ├── LICENSE
    ├── example_wide.csv
    └── example_long.csv
```

Check that the folder and file names in GitHub match this structure. In
particular, the co-abundance folder currently uses a space in its name
(`04_Coabundance Network`).

## Analysis order and workflow-specific instructions

### Target-BIN extraction

1.  Run `01_Binary_Occurrence` once in each of the six dataset
    directories. This creates six binary-occurrence summary files in
    `MAF_0.05_GWAS/Results_BinaryOccurrence/`.
2.  Run `02_Master_BIN_Extractor` once, with `LETTUCE_GWAS_ROOT`
    pointing to the `MAF_0.05_GWAS` directory.

Refer to the README files in the respective R workflow folders for
required inputs, directory layouts, parameters, and expected outputs.

### Paired phenotype audit

`03_GxStage_Phenotype_Audit` is a separate workflow. It can be run
independently and uses the Young- and Mature-stage `.phe` files. Consult
its folder-specific README for setup and execution details.

### Co-abundance network analysis

`04_Coabundance Network` is a separate Python workflow. Consult its
folder-specific README and `requirements.txt` for input formatting,
dependencies, and execution instructions. The included Young- and
Mature-stage CSV files are examples, not the complete project dataset.

### QTL/mQTL hotspot permutation analysis

`05_Hotspot_Permutation_Analysis` is a separate Python workflow. Its
script supports:

-   **Wide-format input:** columns represent traits or groups, with hit
    counts across rows/features.
-   **Long-format input:** rows contain group/class information and a
    hit-count column.

The workflow README documents the command-line arguments and example
commands. Install the dependencies listed in that folder's
`requirements.txt` before running the script. The included
`example_wide.csv` and `example_long.csv` files are minimal example
inputs.

## Software requirements

### R workflows

-   R. Record the exact R version used for each analysis.
-   `data.table` is required by the three R scripts.
-   `progress` is required by the Master BIN Extractor.

Install these R packages with:

``` r
install.packages(c("data.table", "progress"))
```

### Python workflows

-   Python.
-   Install the dependencies separately using the `requirements.txt`
    file in each Python workflow folder.

For example, from the repository root:

``` bash
pip install -r "04_Coabundance Network/requirements.txt"
pip install -r 05_Hotspot_Permutation_Analysis/requirements.txt
```

## External software: GAPIT

GAPIT (Genome Association and Prediction Integrated Tool) was used for
genome-wide association analysis with the FarmCPU method. GAPIT is
publicly available and its source code is not included in this
repository. The R workflows in this repository use FarmCPU association
results as inputs.

Official GAPIT repository: <https://github.com/jiabowang/GAPIT>

## Input data and reproducibility

The workflows expect project directory structures and input file names
documented in their respective folder-specific README files. This
repository does not include the full genotype, phenotype, association,
or metabolite-annotation datasets. Large or private project data should
not be committed to a public GitHub repository.

The target-BIN extraction workflow uses FarmCPU association files from
the MAF 0.05 GWAS dataset. The Master BIN Extractor applies
`MAF >= 0.05` and `P.value <= 1e-5` when extracting SNPs.
Binary-occurrence summaries use `P.value < 1e-5`; when an input
association file contains a MAF column, the script also applies
`MAF >= 0.05`. If the MAF column is absent in the binary-occurrence
input, the file is assumed to have come from the upstream MAF 0.05 GWAS
run.

Example CSV files included with the Python workflows are provided for
demonstrating input structure. They are not substitutes for the original
project data.

## Execution validation

A successful upload to GitHub does not by itself establish that a script
has been runtime-tested. Before using outputs in a manuscript or formal
release, run each workflow in its intended environment with the
appropriate input data and dependencies. Inspect logs and output files,
record software and package versions, and document the input-data
release.

The packaged scripts should also be checked against the exact versions
used to generate the original project results.

## Authors and Contributors

This repository contains computational workflows developed and contributed by researchers involved in the lettuce metabolomics project.

**Repository maintainer**
- Deepti Nigam – Repository organization, workflow integration, documentation, and maintenance.

**Workflow contributions**
- Deepti Nigam – R-based workflows for binary occurrence analysis, target genomic BIN extraction, and G×Stage paired phenotype auditing.
- Ivan Simko – Contributions to the metabolite co-abundance network and QTL/mQTL hotspot permutation workflows.

Please refer to the associated manuscript for the complete scientific author list and institutional affiliations.

We acknowledge all contributors for their contributions to the development, analysis, and documentation of these workflows.


## Suggested citation and attribution

If these workflows support a publication, cite the associated manuscript
and provide the repository release/tag or commit hash used to generate
the reported results.

Retain the appropriate contributor attribution and applicable license
information for each contributed workflow. The co-abundance network and
hotspot permutation contributions should be attributed to Ivan Simko
according to the agreed authorship and licensing arrangements. Keep
workflow-specific license files with their respective contributions
unless the contributors agree otherwise.
