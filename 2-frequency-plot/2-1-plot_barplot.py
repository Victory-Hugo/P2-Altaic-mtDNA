#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Plot haplogroup frequency stacked bar charts."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd


def read_color_map(color_tsv: str) -> dict[str, str]:
    """Read a two-column color table."""
    color_df = pd.read_csv(color_tsv, sep="\t", header=None, names=["Haplogroup", "Color"], dtype=str)
    return dict(zip(color_df["Haplogroup"], color_df["Color"]))


def plot_barplot(args: argparse.Namespace) -> None:
    figure_dir = Path(args.output_figure_dir)
    report_dir = Path(args.output_report_dir)
    figure_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    freq = pd.read_csv(args.bar_frequency, sep="\t")
    counts = pd.read_csv(args.bar_counts, sep="\t")
    if "Category" not in freq.columns:
        raise KeyError("Barplot frequency matrix is missing the Category column")

    plot_data = freq.set_index("Category")
    haplogroups = list(plot_data.columns)
    color_map = read_color_map(args.color_tsv)
    missing_colors = [hap for hap in haplogroups if hap not in color_map]
    colors = [color_map.get(hap, "#BDBDBD") for hap in haplogroups]

    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["font.size"] = 8

    width = max(14, min(80, 0.32 * len(plot_data) + 8))
    fig, ax = plt.subplots(figsize=(width, 9))
    plot_data.plot(kind="bar", stacked=True, color=colors, width=0.85, ax=ax, linewidth=0)
    ax.set_xlabel("")
    ax.set_ylabel("Haplogroup frequency")
    ax.set_ylim(0, 1)
    ax.set_title("mtDNA haplogroup frequency by population/geographic category")
    ax.tick_params(axis="x", labelrotation=90, labelsize=6)
    ax.legend(title="Haplogroup", bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=7, title_fontsize=8)
    fig.tight_layout()

    pdf_path = figure_dir / "haplogroup_frequency_barplot.pdf"
    png_path = figure_dir / "haplogroup_frequency_barplot.png"
    fig.savefig(pdf_path)
    fig.savefig(png_path, dpi=300)
    plt.close(fig)

    counts.to_csv(report_dir / "barplot_category_counts.tsv", sep="\t", index=False, encoding="utf-8")
    pd.DataFrame({"Missing_Color_Haplogroup": missing_colors}).to_csv(
        report_dir / "barplot_missing_colors.tsv", sep="\t", index=False, encoding="utf-8"
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Plot haplogroup frequency stacked bar charts")
    parser.add_argument("--bar-frequency", required=True)
    parser.add_argument("--bar-counts", required=True)
    parser.add_argument("--color-tsv", required=True)
    parser.add_argument("--output-figure-dir", required=True)
    parser.add_argument("--output-report-dir", required=True)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    plot_barplot(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
