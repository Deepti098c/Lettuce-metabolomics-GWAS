# Metabolic Co-Abundance Network Construction and Core-Periphery Visualization

Custom Python script for constructing stage-specific metabolite co-abundance networks from pairwise Pearson correlations (`|r| > threshold`) and rendering side-by-side radial core-periphery network visualizations.

## Methodological Overview

1. **Correlation & Adjacency Construction:** Computes pairwise Pearson correlation matrices across all metabolites independently for each developmental stage (e.g., Young and Mature) and retains undirected edges exceeding `|r| > 0.65` (excluding self-loops).
2. **Locked Core-Periphery Radial Layout:**
   * Chemical classes are arranged equidistantly around a main circle (`R = 11.0`).
   * Within each chemical class cluster, metabolites are ranked by their combined node degree across both stages (`deg_total = deg_young + deg_mature`).
   * High-degree hub metabolites are placed near the cluster core (`r ≈ 0.2`) and lower-degree metabolites radiate outward toward the periphery (`r ≈ 2.2`) using area-preserving square-root radial spacing (`sqrt(norm_rank)`) and deterministic uniform random angles (`seed = 42`), preserving identical node positions across panels.
3. **Comparative Visualization:** Renders vector PDF and 300 DPI PNG side-by-side panels highlighting intra- and inter-class connectivity shifts across stages.

## Input CSV Format

Both input CSV files (`--young` and `--mature`) expect no header row (`header=None`) with the following layout:
* **Columns `0` and `1`:** Sample/accession metadata columns (ignored during correlation calculation).
* **Row `0`, Columns `2..N`:** Metabolite chemical class labels (e.g., `Alkaloids`, `Flavonoids`, `Phenolic acids`).
* **Row `1`, Columns `2..N`:** Unique metabolite identifiers.
* **Rows `2..M`, Columns `2..N`:** Numeric metabolite abundance values across samples/accessions.

## Repository / Archive Contents

* `coabundance_network.py` — Main network construction and plotting script.
* `requirements.txt` — Python package dependencies.
* `LICENSE` — MIT License.
* `example_young.csv` & `example_mature.csv` — Minimal synthetic example tables illustrating the expected CSV layout.

## Usage

Install dependencies:

```bash
pip install -r requirements.txt
```

Run with your stage datasets:

```bash
python coabundance_network.py \
  --young "Young-1905x496(sorted).csv" \
  --mature "Mature-1905x496(sorted).csv" \
  --threshold 0.65 \
  --output-prefix metabolic_network_core_periphery
```

## Citation

If you use this code, please cite the associated manuscript.
