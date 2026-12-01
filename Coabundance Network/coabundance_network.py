#!/usr/bin/env python3
"""
Metabolic Co-Abundance Network Construction and Core-Periphery Visualization.

Constructs stage-specific Pearson correlation networks across metabolite abundance
profiles and renders a comparative two-panel radial core-periphery network figure.
Within each chemical class cluster, nodes are ordered by combined connectivity
degree across stages so high-degree hubs occupy the cluster core while lower-degree
metabolites occupy the periphery, maintaining identical node coordinates across panels.
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np
import pandas as pd


def configure_publication_style() -> None:
    """Configure vector-safe sans-serif typography for publication output."""
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["font.sans-serif"] = "Arial"
    plt.rcParams["font.family"] = "sans-serif"


def load_stage_matrix(csv_path: Path):
    """
    Load a metabolite abundance table structured as:
      - Row 0, cols 2..N: chemical class labels
      - Row 1, cols 2..N: metabolite identifiers
      - Rows 2..M, cols 2..N: numeric abundance matrix (samples x metabolites)
    """
    df = pd.read_csv(csv_path, header=None)
    met_classes = df.iloc[0, 2:].astype(str).values
    met_ids = df.iloc[1, 2:].astype(str).values
    data = df.iloc[2:, 2:].values.astype(float)
    return met_classes, met_ids, data


def compute_core_periphery_layout(
    met_classes: np.ndarray,
    met_ids: np.ndarray,
    deg_total: np.ndarray,
    r_main: float = 11.0,
    max_r: float = 2.2,
    core_r: float = 0.2,
    seed: int = 42,
):
    """
    Place chemical classes evenly on a circle of radius `r_main` and position
    metabolites within each class cluster by descending total degree (core to periphery).
    """
    unique_classes = list(pd.Series(met_classes).unique())
    class_colors_list = [
        "#EBB8A2", "#BDE0FE", "#FFC8DD", "#CDB4DB", "#D8E2DC",
        "#F4ACB7", "#B9FBC0", "#FFE5D9", "#A3C4F3", "#FFCFD2",
        "#F1C0E8", "#CFBAF0",
    ]
    class_color_map = {
        cls: class_colors_list[i % len(class_colors_list)]
        for i, cls in enumerate(unique_classes)
    }
    node_colors = [class_color_map[cls] for cls in met_classes]

    num_classes = len(unique_classes)
    class_centers = {
        cls: (
            r_main * np.cos(2 * np.pi * i / num_classes),
            r_main * np.sin(2 * np.pi * i / num_classes),
        )
        for i, cls in enumerate(unique_classes)
    }

    rng = np.random.default_rng(seed)
    pos = {}
    for cls in unique_classes:
        cls_indices = np.where(met_classes == cls)[0]
        cx, cy = class_centers[cls]
        cls_degrees = deg_total[cls_indices]

        sorted_order = np.argsort(-cls_degrees)
        n_nodes = len(cls_indices)

        for rank, idx in enumerate(sorted_order):
            m_id = met_ids[cls_indices[idx]]
            norm_rank = rank / max(1, n_nodes - 1)
            r_cluster = core_r + (max_r - core_r) * np.sqrt(norm_rank)
            theta = 2 * np.pi * rng.random()
            pos[m_id] = (cx + r_cluster * np.cos(theta), cy + r_cluster * np.sin(theta))

    return pos, class_centers, node_colors


def build_coabundance_figure(
    young_csv: Path,
    mature_csv: Path,
    output_prefix: str = "metabolic_network_core_periphery",
    threshold: float = 0.65,
    seed: int = 42,
    dpi: int = 300,
) -> None:
    """Compute correlation networks and export PDF and PNG comparative figures."""
    configure_publication_style()

    met_classes_y, met_ids_y, data_y = load_stage_matrix(young_csv)
    met_classes_m, met_ids_m, data_m = load_stage_matrix(mature_csv)

    if not np.array_equal(met_ids_y, met_ids_m):
        raise ValueError("Metabolite ID columns do not match between Young and Mature input files.")

    met_classes = met_classes_y
    met_ids = met_ids_y

    corr_y = pd.DataFrame(data_y, columns=met_ids).corr().values
    corr_m = pd.DataFrame(data_m, columns=met_ids).corr().values

    n_met = len(corr_y)
    diag_mask = ~np.eye(n_met, dtype=bool)
    adj_y = (np.abs(corr_y) > threshold) & diag_mask
    adj_m = (np.abs(corr_m) > threshold) & diag_mask

    deg_total = adj_y.sum(axis=1) + adj_m.sum(axis=1)
    pos, class_centers, node_colors = compute_core_periphery_layout(
        met_classes, met_ids, deg_total, seed=seed
    )

    edges_y_idx = np.where(np.triu(adj_y))
    edges_m_idx = np.where(np.triu(adj_m))

    fig, axes = plt.subplots(1, 2, figsize=(18, 9.5), dpi=dpi)
    titles = [
        f"Young stage\nEdges (|r| > {threshold}): {len(edges_y_idx[0]):,}",
        f"Mature stage\nEdges (|r| > {threshold}): {len(edges_m_idx[0]):,}",
    ]

    for ax, title in zip(axes, titles):
        ax.set_title(title, fontsize=15, fontweight="bold", pad=15)
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_xlim(-18.5, 18.5)
        ax.set_ylim(-18.5, 18.5)

    lines_y = [[pos[met_ids[u]], pos[met_ids[v]]] for u, v in zip(edges_y_idx[0], edges_y_idx[1])]
    axes[0].add_collection(LineCollection(lines_y, colors="#b83227", alpha=0.08, linewidths=0.35))

    lines_m = [[pos[met_ids[u]], pos[met_ids[v]]] for u, v in zip(edges_m_idx[0], edges_m_idx[1])]
    axes[1].add_collection(LineCollection(lines_m, colors="#2b5c8f", alpha=0.025, linewidths=0.25))

    x_coords = [pos[m][0] for m in met_ids]
    y_coords = [pos[m][1] for m in met_ids]

    for ax in axes:
        ax.scatter(x_coords, y_coords, c=node_colors, s=14, zorder=5, edgecolors="black", linewidths=0.25)
        for cls, (cx, cy) in class_centers.items():
            angle = np.arctan2(cy, cx)
            lx = cx + 3.8 * np.cos(angle)
            ly = cy + 3.8 * np.sin(angle)
            cls_display = cls.replace(" and ", " &\n")
            ax.text(
                lx,
                ly,
                cls_display,
                fontsize=9.5,
                fontweight="bold",
                ha="center",
                va="center",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#999999", alpha=0.95),
            )

    plt.tight_layout()
    pdf_path = f"{output_prefix}.pdf"
    png_path = f"{output_prefix}.png"
    plt.savefig(pdf_path, format="pdf", bbox_inches="tight")
    plt.savefig(png_path, format="png", dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {pdf_path} and {png_path}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build comparative core-periphery metabolite co-abundance network figures."
    )
    parser.add_argument("--young", default="Young-1905x496(sorted).csv", help="Path to Young stage CSV.")
    parser.add_argument("--mature", default="Mature-1905x496(sorted).csv", help="Path to Mature stage CSV.")
    parser.add_argument(
        "--output-prefix",
        "-o",
        default="metabolic_network_core_periphery",
        help="Prefix for output .pdf and .png files.",
    )
    parser.add_argument("--threshold", "-t", type=float, default=0.65, help="Absolute Pearson |r| cutoff.")
    parser.add_argument("--seed", "-s", type=int, default=42, help="Random seed for layout angles.")
    parser.add_argument("--dpi", type=int, default=300, help="Resolution (DPI) for PNG output.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    build_coabundance_figure(
        young_csv=Path(args.young),
        mature_csv=Path(args.mature),
        output_prefix=args.output_prefix,
        threshold=args.threshold,
        seed=args.seed,
        dpi=args.dpi,
    )


if __name__ == "__main__":
    main()
