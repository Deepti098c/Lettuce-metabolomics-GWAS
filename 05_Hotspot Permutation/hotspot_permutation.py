#!/usr/bin/env python3
"""
Genome-Wide QTL / mQTL Hotspot Threshold and Background Distribution Analysis.

Implements three approaches for evaluating significant hit clustering across
genomic bins given a set of per-feature/per-experiment hit counts:
  1. Matrix-constrained permutation (sampling without replacement per row/feature,
     preserving per-feature hit counts and preventing multiple hits from a single
     feature within the same bin).
  2. Unconstrained shuffle (global sampling with replacement across all hits).
  3. Theoretical Poisson tail threshold (Bonferroni-adjusted across bins).

Supports both wide-format input (each column is a trait/class/group) and
long-format input (grouping column, feature/metabolite ID column, and count column).
"""

import argparse
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from scipy.stats import poisson


def compute_hotspot_thresholds(
    counts_list,
    total_bins: int = 234,
    num_permutations: int = 1000,
    alpha: float = 0.05,
    seed: int = 42,
) -> Optional[dict]:
    """Compute empirical and theoretical hotspot thresholds for a collection of hit counts."""
    counts = [int(x) for x in counts_list if not pd.isna(x)]
    num_units = len(counts)
    total_hits = sum(counts)

    if num_units == 0 or total_hits == 0:
        return None
    if any(c > total_bins for c in counts):
        raise ValueError(
            f"A single feature has more hits than total_bins ({total_bins}); "
            "sampling without replacement per feature requires count <= total_bins."
        )

    rng = np.random.default_rng(seed)
    thresh_idx = max(0, int(np.ceil((1.0 - alpha) * num_permutations)) - 1)

    # 1. Matrix-constrained permutation (without replacement per row/feature)
    max_counts_constrained = np.empty(num_permutations, dtype=int)
    for p in range(num_permutations):
        sim_bins = np.zeros(total_bins, dtype=int)
        for hits_to_place in counts:
            if hits_to_place > 0:
                chosen_bins = rng.choice(total_bins, size=hits_to_place, replace=False)
                sim_bins[chosen_bins] += 1
        max_counts_constrained[p] = sim_bins.max()
    max_counts_constrained.sort()
    matrix_threshold = int(max_counts_constrained[thresh_idx])

    # 2. Unconstrained shuffle (with replacement globally)
    max_counts_unconstrained = np.empty(num_permutations, dtype=int)
    for p in range(num_permutations):
        shuffled_bins = rng.integers(0, total_bins, size=total_hits)
        sim_bins = np.bincount(shuffled_bins, minlength=total_bins)
        max_counts_unconstrained[p] = sim_bins.max()
    max_counts_unconstrained.sort()
    unconstrained_threshold = int(max_counts_unconstrained[thresh_idx])

    # 3. Theoretical Poisson threshold (Bonferroni-adjusted across bins)
    lam = total_hits / total_bins
    adjusted_alpha = alpha / total_bins
    poisson_threshold = 0
    for k in range(total_hits):
        if poisson.sf(k, lam) < adjusted_alpha:
            poisson_threshold = k + 1
            break

    # Expected background distribution under matrix-constrained null
    dist_counts = np.zeros(num_units + 1, dtype=float)
    for p in range(num_permutations):
        sim_bins = np.zeros(total_bins, dtype=int)
        for hits_to_place in counts:
            if hits_to_place > 0:
                chosen_bins = rng.choice(total_bins, size=hits_to_place, replace=False)
                sim_bins[chosen_bins] += 1
        freq = np.bincount(sim_bins, minlength=num_units + 1)
        dist_counts += freq[: num_units + 1]
    avg_distribution = dist_counts / num_permutations

    return {
        "num_units": num_units,
        "total_hits": total_hits,
        "matrix_thresh": matrix_threshold,
        "unconstrained_thresh": unconstrained_threshold,
        "poisson_thresh": poisson_threshold,
        "avg_dist": avg_distribution,
    }


def format_distribution_table(avg_dist: np.ndarray, total_bins: int) -> str:
    """Format expected bin counts across hit densities as a readable text table."""
    lines = [
        "",
        "Expected Background Noise Distribution (Pure Chance):",
        f"Hits/Bin    Expected Number of Bins (Total: {total_bins})",
        "-" * 60,
    ]
    for hits, bin_count in enumerate(avg_dist):
        if bin_count > 0.05:
            bar_len = int(round(bin_count * 50 / total_bins))
            bar = "#" * bar_len
            lines.append(f"   {hits:<5}    {bar:<15} ({bin_count:.1f} bins)")
    return "\n".join(lines)


def run_wide_format(df: pd.DataFrame, total_bins: int, num_permutations: int, alpha: float, seed: int) -> None:
    print("=" * 75)
    print(f"GENOME-WIDE HOTSPOT ANALYSIS - WIDE FORMAT (BINS: {total_bins} | ALPHA: {alpha})")
    print("=" * 75)
    for col in df.columns:
        res = compute_hotspot_thresholds(df[col], total_bins, num_permutations, alpha, seed)
        if res:
            print(f"\nTRAIT / GROUP: {col}")
            print(f"  -> Detected {res['num_units']} rows/features")
            print(f"  -> Total cumulative QTL hits: {res['total_hits']}")
            print("-" * 75)
            print(f"  1. Matrix-Constrained Threshold:   {res['matrix_thresh']} hits/bin  <-- [RECOMMENDED]")
            print(f"  2. Unconstrained Shuffle Threshold: {res['unconstrained_thresh']} hits/bin")
            print(f"  3. Theoretical Poisson Threshold:  {res['poisson_thresh']} hits/bin")
            print(format_distribution_table(res["avg_dist"], total_bins))
            print("=" * 75)


def run_long_format(
    df: pd.DataFrame,
    group_col_idx: int,
    count_col_idx: int,
    total_bins: int,
    num_permutations: int,
    alpha: float,
    seed: int,
) -> None:
    group_col = df.columns[group_col_idx]
    print("=" * 75)
    print(f"GENOME-WIDE HOTSPOT ANALYSIS - LONG FORMAT (BINS: {total_bins} | ALPHA: {alpha})")
    print("=" * 75)
    for group_name, grp_df in df.groupby(group_col, dropna=True):
        counts_series = grp_df.iloc[:, count_col_idx]
        res = compute_hotspot_thresholds(counts_series, total_bins, num_permutations, alpha, seed)
        if res:
            print(f"\nGROUP / CLASS: {group_name}")
            print(f"  -> Total individual features/metabolites: {res['num_units']}")
            print(f"  -> Total cumulative QTL hits:             {res['total_hits']}")
            print("-" * 75)
            print(f"  1. Matrix-Constrained Threshold:   {res['matrix_thresh']} hits/bin  <-- [RECOMMENDED]")
            print(f"  2. Unconstrained Shuffle Threshold: {res['unconstrained_thresh']} hits/bin")
            print(f"  3. Theoretical Poisson Threshold:  {res['poisson_thresh']} hits/bin")
            print(format_distribution_table(res["avg_dist"], total_bins))
            print("=" * 75)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Permutation and Poisson hotspot threshold analysis for GWAS/mGWAS."
    )
    parser.add_argument("--input", "-i", default="Sheet1.csv", help="Path to input CSV file.")
    parser.add_argument(
        "--format",
        "-f",
        choices=["wide", "long"],
        default="wide",
        help="Input table layout: 'wide' (one column per group/trait) or 'long' (grouped rows).",
    )
    parser.add_argument("--bins", "-b", type=int, default=234, help="Total number of genomic bins.")
    parser.add_argument("--permutations", "-p", type=int, default=1000, help="Number of permutations.")
    parser.add_argument("--alpha", "-a", type=float, default=0.05, help="Significance threshold (e.g., 0.05).")
    parser.add_argument("--seed", "-s", type=int, default=42, help="Random seed for reproducibility.")
    parser.add_argument("--group-col-idx", type=int, default=0, help="0-based group column index (long format).")
    parser.add_argument("--count-col-idx", type=int, default=2, help="0-based count column index (long format).")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    input_path = Path(args.input)
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    df = pd.read_csv(input_path)
    if args.format == "wide":
        run_wide_format(df, args.bins, args.permutations, args.alpha, args.seed)
    else:
        run_long_format(
            df, args.group_col_idx, args.count_col_idx, args.bins, args.permutations, args.alpha, args.seed
        )


if __name__ == "__main__":
    main()
