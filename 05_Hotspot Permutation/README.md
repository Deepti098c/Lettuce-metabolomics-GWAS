# Matrix-Constrained Permutation for Genome-Wide QTL / mQTL Hotspot Detection

Custom Python implementation for estimating genome-wide significance thresholds and expected background noise distributions for QTL / mQTL hotspot identification across genomic bins.

## Methodological Overview

For each trait, group, or metabolite class, the script evaluates three null models across `TOTAL_BINS` genomic bins at significance level `ALPHA`:

1. **Matrix-Constrained Permutation (Recommended):** Each row/feature (e.g., metabolite or experiment) with `k` hits places `k` hits **without replacement** across the `TOTAL_BINS` bins per permutation. This preserves the observed per-feature hit count vector and prevents a single feature from contributing multiple hits to the same bin within a permutation. The empirical threshold is taken at the `(1 - alpha)` quantile of maximum bin counts across permutations.
2. **Unconstrained Shuffle:** Places all `total_hits` **with replacement** across all bins per permutation, ignoring row-wise constraints.
3. **Theoretical Poisson:** Models bin counts under a Poisson distribution with mean `lambda = total_hits / TOTAL_BINS` using a Bonferroni-adjusted per-bin significance cutoff (`alpha / TOTAL_BINS`).

## Repository / Archive Contents

* `hotspot_permutation.py` — Unified script supporting both `wide` (columns as traits/groups) and `long` (grouped rows with a count column) CSV inputs.
* `requirements.txt` — Python package dependencies.
* `LICENSE` — MIT License (or update to match your preferred repository/agency release terms).
* `example_wide.csv` — Minimal synthetic example in wide format.
* `example_long.csv` — Minimal synthetic example in long format.

## Usage

Install dependencies:

```bash
pip install -r requirements.txt
```

Run on a **wide-format** CSV (each column contains hit counts per row/feature):

```bash
python hotspot_permutation.py --input example_wide.csv --format wide --bins 234 --permutations 1000 --alpha 0.05 --seed 42
```

Run on a **long-format** CSV (default: column index `0` = group/class, column index `2` = hit count):

```bash
python hotspot_permutation.py --input example_long.csv --format long --group-col-idx 0 --count-col-idx 2 --bins 234 --permutations 1000 --alpha 0.05 --seed 42
```

## Citation

If you use this code, please cite the associated manuscript.
