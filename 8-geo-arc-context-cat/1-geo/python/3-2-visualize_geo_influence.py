#!/usr/bin/env python3
"""
Step 3-2: visualize stacked bar charts showing the degree of geographic-source
          haplogroup influence on each population

Inputs: three TSV files output by step 3-1
Outputs: corresponding PDF figures (publication quality, editable vector fonts)

Color scheme (discrete palette-1 + discrete palette-2, 8 colors, n=8):
  northern East Asia    → #0072b2  (discrete-1 color 1)
  southern East Asia    → #56b4e9  (discrete-1 color 2)
  eastern Siberia       → #009e73  (discrete-1 color 3)
  Qinghai-Xizang Plateau→ #f0e442  (discrete-1 color 4)
  Southeast Asia        → #e69f00  (discrete-1 color 5)
  South Asia            → #d55e00  (discrete-1 color 6)
  Near East             → #8ecae6  (discrete-2 color 1)
  Western Eurasia       → #219ebc  (discrete-2 color 2)
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import pandas as pd

# Global font settings: ensure PDF fonts remain editable (not converted to paths)
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]

# ─────────────────────────────────────────────
# Color definitions (discrete palette-1 + palette-2, n=9)
# ─────────────────────────────────────────────
GEO_COLORS: dict[str, str] = {
    "northern East Asia":     "#0072b2",
    "southern East Asia":     "#56b4e9",
    "eastern Siberia":        "#009e73",
    "Qinghai-Xizang Plateau": "#f0e442",
    "Southeast Asia":         "#e69f00",
    "South Asia":             "#d55e00",
    "Near East":              "#8ecae6",
    "Western Eurasia":        "#219ebc",
}

# Display order of geographic categories (stacking order, bottom to top)
# Stacking order (bottom to top), consistent with GEO_COLORS key order
GEO_ORDER = list(GEO_COLORS.keys())


def plot_stacked_bar(
    df: pd.DataFrame,
    group_col: str,
    geo_order: list[str],
    geo_colors: dict[str, str],
    title: str,
    output_path: str,
    figsize_per_bar: float = 0.45,
    min_width: float = 8.0,
) -> None:
    """
    Draw a horizontal stacked bar chart showing the proportion of haplogroups
    from different geographic origins for each population.

    Parameters:
      df              — DataFrame with group_col and geo columns
      group_col       — grouping column name (row labels)
      geo_order       — display order of geographic categories (stacking bottom to top)
      geo_colors      — {geographic category -> hex color}
      title           — chart title
      output_path     — output PDF path
      figsize_per_bar — height per bar (inches)
      min_width       — minimum chart width (inches)
    """
    # Keep only geo columns actually present in the data (maintain order)
    available_geos = [g for g in geo_order if g in df.columns]
    labels = df[group_col].tolist()

    n_groups = len(labels)
    fig_height = max(n_groups * figsize_per_bar + 1.5, 3.0)
    fig_width = max(min_width, 7.0)

    fig, ax = plt.subplots(figsize=(fig_width, fig_height))

    # Draw a horizontal stacked bar chart.
    left = pd.Series([0.0] * n_groups, index=df.index)
    bar_height = 0.72

    for geo in available_geos:
        vals = df[geo].fillna(0).values
        color = geo_colors.get(geo, "#cccccc")
        ax.barh(
            y=range(n_groups),
            width=vals,
            left=left.values,
            height=bar_height,
            color=color,
            label=geo,
            edgecolor="white",
            linewidth=0.3,
        )
        left = left + vals

    # Y-axis labels (population names from top to bottom).
    ax.set_yticks(range(n_groups))
    ax.set_yticklabels(labels, fontsize=7)
    ax.invert_yaxis()  # Keep the first row at the top.

    # X-axis formatting
    ax.set_xlim(0, 1)
    ax.set_xlabel("Proportion", fontsize=9)
    ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(xmax=1, decimals=0))
    ax.tick_params(axis="x", labelsize=8)

    # Add sample-size annotations on the right side of each bar.
    if "n_samples" in df.columns:
        for i, n in enumerate(df["n_samples"]):
            ax.text(
                1.01, i, f"n={n}",
                va="center", ha="left", fontsize=6.5,
                color="#555555",
            )

    # Legend placement on the right or bottom.
    handles = [
        mpatches.Patch(facecolor=geo_colors.get(g, "#cccccc"), label=g)
        for g in available_geos
    ]
    ax.legend(
        handles=handles,
        loc="lower right",
        bbox_to_anchor=(1.0, -0.02),
        fontsize=7,
        frameon=True,
        framealpha=0.9,
        edgecolor="#cccccc",
        ncol=1,
    )

    ax.set_title(title, fontsize=10, pad=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Reference lines at 0.25 intervals.
    for xv in [0.25, 0.5, 0.75]:
        ax.axvline(xv, color="#dddddd", linewidth=0.6, zorder=0)

    plt.tight_layout(rect=[0, 0, 0.85, 1])
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(out_p), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"      Saved figure: {out_p}", flush=True)


# ─────────────────────────────────────────────
# Main workflow
# ─────────────────────────────────────────────

def run(
    input_dir: str,
    output_dir: str,
) -> int:
    in_dir = Path(input_dir)
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Input/output configuration for three grouping dimensions.
    tasks = [
        {
            "tsv": "geo_influence_by_population_province.tsv",
            "group_col": "Population_Province",
            "title": "Haplogroup Geographic Source Influence by Population × Province",
            "figure": "geo_influence_by_population_province.pdf",
        },
        {
            "tsv": "geo_influence_by_population.tsv",
            "group_col": "Population",
            "title": "Haplogroup Geographic Source Influence by Population",
            "figure": "geo_influence_by_population.pdf",
        },
        {
            "tsv": "geo_influence_by_province.tsv",
            "group_col": "Province",
            "title": "Haplogroup Geographic Source Influence by Province",
            "figure": "geo_influence_by_province.pdf",
        },
    ]

    for task in tasks:
        tsv_path = in_dir / task["tsv"]
        if not tsv_path.exists():
            print(f"[3-2] Skipping: {tsv_path} does not exist", flush=True)
            continue

        print(f"[3-2] Drawing [{task['group_col']}]...", flush=True)
        df = pd.read_csv(tsv_path, sep="\t", encoding="utf-8")

        out_path = out_dir / task["figure"]
        plot_stacked_bar(
            df=df,
            group_col=task["group_col"],
            geo_order=GEO_ORDER,
            geo_colors=GEO_COLORS,
            title=task["title"],
            output_path=str(out_path),
        )

    print("[3-2] Done.", flush=True)
    return 0


# ─────────────────────────────────────────────
# Dual module entry point
# ─────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Step 3-2: draw stacked bar charts for geographic-source haplogroup influence by population"
    )
    p.add_argument("--input-dir", required=True,
                   help="Directory containing TSV files produced by Step 3-1")
    p.add_argument("--output-dir", required=True,
                   help="Figure output directory")
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return run(
        input_dir=args.input_dir,
        output_dir=args.output_dir,
    )


if __name__ == "__main__":
    raise SystemExit(main())
