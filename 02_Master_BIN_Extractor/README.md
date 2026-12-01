# Master BIN Extractor

## Purpose

This script integrates the six binary-occurrence summaries with the corresponding FarmCPU association results and extracts significant SNPs located in six predefined target genomic BINs.

## Script

`BIN_Extractor_v16.1.R`

## Target BINs

| BIN | Chromosome | 10-Mb bin index |
|---|---:|---:|
| 1.04 | 1 | 4 |
| 2.01 | 2 | 1 |
| 2.07 | 2 | 7 |
| 4.05 | 4 | 5 |
| 4.18 | 4 | 18 |
| 7.17 | 7 | 17 |

## Input directory

Set `LETTUCE_GWAS_ROOT` to the **MAF_0.05_GWAS directory itself**. This directory is expected to contain:

- The six dataset folders listed in the root repository README.
- `Results_BinaryOccurrence/` containing all six `BinaryOcc_..._MAF05.csv` files produced by the Binary Occurrence Analysis.
- Exactly one `Metabolite_Annotation_Table.csv` file somewhere below this root directory.

The annotation table must contain these columns: `Metabolite_ID`, `Compound`, `Class_I`, and `Class_II`.

Each dataset folder must contain the corresponding FarmCPU association result files. The script prefers NYC when both NYC and Kansas files are found for the same trait.

## Parameters and filters

- BIN size: 10,000,000 bp.
- P-value threshold: `Pvalue <= 1e-5`.
- Minor allele frequency: `MAF >= 0.05`.
- The FarmCPU result must contain `SNP`, chromosome (`Chr` or `CHROM`), position (`Pos` or `POS`), p-value (`P.value` or `Pvalue`), `MAF`, and effect (`effect` or `Effect`).

The script requires a MAF column and explicitly applies the 0.05 threshold during final SNP extraction.

## Run

```bash
export LETTUCE_GWAS_ROOT="/path/to/MAF_0.05_GWAS"
Rscript /path/to/BIN_Extractor_v16.1.R
```

## Outputs

Created under `MAF_0.05_GWAS/Ivan_BIN_results/`:

- `Dataset_Metadata.csv` – dataset paths, stage/type metadata, and FarmCPU file counts.
- `Candidate_Traits.csv` – traits found in the six target BINs from binary occurrence summaries.
- `Ivan_Target_BINs_Final.csv` – final significant SNP table with trait, annotation, dataset, stage, BIN, SNP, position, MAF, effect, p-value, and LOD fields where available.
- `BIN_Extractor_v16.1.log` – run log.

## Checks and interpretation

- Run the Binary Occurrence Analysis first and confirm all six expected files exist.
- Confirm all six dataset directories exist and contain FarmCPU results.
- Confirm the annotation table has the required column names.
- Inspect the log for skipped traits or missing columns.
- If no candidate traits or no SNPs pass the final filters, the script stops with an informative error rather than writing an empty final result.

The final table is restricted to the six predefined BINs and the stated P-value/MAF filters; it is not a genome-wide list of all significant SNPs.
