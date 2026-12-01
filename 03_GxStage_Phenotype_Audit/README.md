# GxStage Paired Phenotype Audit

## Purpose and scope

This script prepares and audits paired Young and Mature metabolite phenotypes by matching accessions using `Taxa`. It generates QC and paired-contrast tables for downstream genotype-by-stage analysis.

**Important:** This script does not fit a GWAS, a mixed model, or a genotype-by-stage interaction model. It does not read the genotype HapMap or PCA files.

## Script

`GxStage_paired_phenotype_audit.R`

## Input directory

Set `LETTUCE_NORMALIZED_ROOT` to the directory that contains the `MAF_0.05_GWAS` folder (the parent of `MAF_0.05_GWAS`). The script expects these six dataset directories below `MAF_0.05_GWAS`:

- Widely targeted: Young and Mature.
- Anthocyanidins: Young and Mature.
- Phytohormones: Young and Mature.

Each dataset directory must contain exactly one `.phe` file. Each phenotype file must have `Taxa` as a column, or its first column must contain the accession IDs, with one column per feature/metabolite.

## Pairing and QC rules

- Young and Mature accessions are matched by `Taxa`, not by row order.
- `GBS-329` and `GBS-330` are excluded.
- `GBS-361` and `GBS-362` are retained in the matched ID set but their feature values are set to missing.
- A feature is included in the paired-contrast output only when at least 100 accessions have finite values at both stages (`MIN_PAIRED_N = 100`).
- The contrast is calculated as `Mature - Young` (`Delta_Old_minus_Young`).
- By default, all shared features are audited. To restrict the audit to selected features, set `PILOT_FEATURES` in the script.

## Run

```bash
export LETTUCE_NORMALIZED_ROOT="/path/to/GWAS_normalized_Data"
Rscript /path/to/GxStage_paired_phenotype_audit.R
```

## Outputs

Created under `GWAS_normalized_Data/GxStage_paired_phenotype_audit/`:

- `GxStage_feature_pairing_QC.csv` – per-dataset/per-feature sample counts, zero counts, paired sample count, delta standard deviation, and minimum-N eligibility.
- `GxStage_paired_contrasts.csv` – paired Taxa, dataset, feature, Young, Mature, and Mature-minus-Young values for eligible features.
- `GxStage_run_summary.csv` – key exclusions, lost-sample handling, and audit-only status.

## Checks

- Confirm `LETTUCE_NORMALIZED_ROOT` points to the parent of `MAF_0.05_GWAS`.
- Confirm each of the six dataset directories exists.
- Confirm exactly one `.phe` file exists in each directory.
- Check duplicate `Taxa` values; the script stops if duplicates are found.
- Review paired sample counts and eligibility in `GxStage_feature_pairing_QC.csv`.

Do not describe these outputs as GWAS associations. They are paired phenotype and QC outputs only.
