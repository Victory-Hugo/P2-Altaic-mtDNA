#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build haplogroup frequency matrices, heatmap z-score matrices, and audit tables."""

import argparse
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd


def normalize_text(value: object) -> object:
    """Clean whitespace and missing values from Excel text fields."""
    if pd.isna(value):
        return pd.NA
    text = str(value).strip()
    if text == "" or text.lower() in {"nan", "none", "unknown"}:
        return pd.NA
    return text


def normalize_population(value: object) -> object:
    """Standardize ethnic group labels to ensure output names match task requirements."""
    text = normalize_text(value)
    if pd.isna(text):
        return pd.NA
    mapping = {
        "Kazak": "Kazakh",
        "Kazakh": "Kazakh",
        "Mongol": "Mongolian",
        "Mongolian": "Mongolian",
    }
    return mapping.get(str(text), str(text))


def make_frequency_matrix(df: pd.DataFrame, category_col: str, hap_col: str) -> pd.DataFrame:
    """Compute frequency matrix by category and haplogroup."""
    counts = df.groupby([category_col, hap_col], dropna=False).size().reset_index(name="Count")
    counts["Frequency"] = counts.groupby(category_col)["Count"].transform(lambda x: x / x.sum())
    matrix = counts.pivot(index=category_col, columns=hap_col, values="Frequency").fillna(0.0)
    return matrix


def make_count_table(df: pd.DataFrame, category_col: str) -> pd.DataFrame:
    """Output sample counts per category."""
    return (
        df.groupby(category_col, dropna=False)
        .size()
        .reset_index(name="Sample_Count")
        .sort_values(["Sample_Count", category_col], ascending=[False, True])
    )


def make_frequency_table(
    df: pd.DataFrame,
    category_col: str,
    hap_col: str,
    category_order: list[str],
    haplogroup_order: list[str],
) -> pd.DataFrame:
    """Output a long-format frequency table fully consistent with the barplot matrix."""
    counts = df.groupby([category_col, hap_col], dropna=False).size().rename("Count")
    sample_counts = df.groupby(category_col, dropna=False).size().rename("Sample_Count")
    full_index = pd.MultiIndex.from_product(
        [category_order, haplogroup_order],
        names=[category_col, hap_col],
    )
    table = counts.reindex(full_index, fill_value=0).reset_index()
    table["Sample_Count"] = table[category_col].map(sample_counts).astype(int)
    table["Frequency"] = table["Count"] / table["Sample_Count"]
    table.insert(0, "Category_Order", table[category_col].map({cat: idx + 1 for idx, cat in enumerate(category_order)}))
    table.insert(
        2,
        "Haplogroup_Order",
        table[hap_col].map({hap: idx + 1 for idx, hap in enumerate(haplogroup_order)}),
    )
    return table.rename(columns={category_col: "Category", hap_col: "Haplogroup"})


def apply_min_count(df: pd.DataFrame, category_col: str, min_count: int) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Filter by category sample count and return an audit table of excluded categories."""
    counts = make_count_table(df, category_col)
    keep = set(counts.loc[counts["Sample_Count"] >= min_count, category_col])
    excluded = counts.loc[counts["Sample_Count"] < min_count].copy()
    return df.loc[df[category_col].isin(keep)].copy(), excluded


def zscore_by_row(matrix: pd.DataFrame) -> pd.DataFrame:
    """Compute z-scores of haplogroup frequencies within each category row."""
    values = matrix.to_numpy(dtype=float)
    means = values.mean(axis=1, keepdims=True)
    stds = values.std(axis=1, ddof=0, keepdims=True)
    zscores = np.divide(values - means, stds, out=np.zeros_like(values), where=stds != 0)
    return pd.DataFrame(zscores, index=matrix.index, columns=matrix.columns)


def ordered_bar_categories(categories: Iterable[str]) -> list[str]:
    """Sort barplot categories according to task requirements."""
    categories = list(categories)

    def rank(category: str) -> tuple[int, str]:
        if category == "Kazakh_Xinjiang":
            return (0, category)
        if "_" not in category:
            return (5, category)
        population, region = category.split("_", 1)
        if population == "Mongolian":
            return (1, region)
        if population == "Manchu":
            return (2, region)
        if population == "Han":
            return (3, region)
        # Other China Population_Province groups come before non-China Population_Country groups.
        if region in CHINA_PROVINCES:
            return (4, f"{population}_{region}")
        return (5, f"{region}_{population}")

    return sorted(categories, key=rank)


CHINA_PROVINCES: set[str] = set()


def write_matrix(matrix: pd.DataFrame, output_path: Path, index_name: str) -> None:
    """Write a matrix with row names to a TSV file."""
    output = matrix.copy()
    output.index.name = index_name
    output.to_csv(output_path, sep="\t", encoding="utf-8")


def build_outputs(args: argparse.Namespace) -> None:
    table_dir = Path(args.output_table_dir)
    report_dir = Path(args.output_report_dir)
    table_dir.mkdir(parents=True, exist_ok=True)
    report_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_excel(args.input_excel, sheet_name=args.sheet)
    required_cols = [
        "ID",
        args.haplogroup_col,
        args.population_col,
        args.province_col,
        args.country_col,
        args.new_sample_col,
    ]
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        raise KeyError(f"Excel is missing required columns: {missing_cols}")

    work = df.copy()
    for col in [args.haplogroup_col, args.population_col, args.province_col, args.country_col, args.new_sample_col]:
        work[col] = work[col].map(normalize_text)
    work["Population_Normalized"] = work[args.population_col].map(normalize_population)

    global CHINA_PROVINCES
    CHINA_PROVINCES = set(work.loc[work[args.country_col] == args.china_value, args.province_col].dropna().astype(str))

    # Barplot: Manchu, Kazakh, and Mongolian populations in China use only new samples from this study; all other categories retain the full sample set.
    bar = work.dropna(subset=[args.haplogroup_col, "Population_Normalized", args.country_col]).copy()
    bar_china = bar.loc[bar[args.country_col] == args.china_value].dropna(subset=[args.province_col]).copy()
    bar_china_before_new_sample_filter = len(bar_china)
    new_sample_mask_for_bar = bar_china[args.new_sample_col].astype(str).str.upper().eq(args.new_sample_yes.upper())
    target_population_mask_for_bar = bar_china["Population_Normalized"].isin(["Manchu", "Kazakh", "Mongolian"])
    bar_china = bar_china.loc[~target_population_mask_for_bar | new_sample_mask_for_bar].copy()
    bar_china_after_new_sample_filter = len(bar_china)
    bar_other = bar.loc[bar[args.country_col] != args.china_value].copy()
    bar_china["Bar_Category"] = bar_china["Population_Normalized"].astype(str) + "_" + bar_china[args.province_col].astype(str)
    bar_other["Bar_Category"] = bar_other["Population_Normalized"].astype(str) + "_" + bar_other[args.country_col].astype(str)
    bar = pd.concat([bar_china, bar_other], ignore_index=True)
    bar_filtered, bar_excluded = apply_min_count(bar, "Bar_Category", args.min_sample_count)
    bar_counts = make_count_table(bar_filtered, "Bar_Category")
    bar_freq = make_frequency_matrix(bar_filtered, "Bar_Category", args.haplogroup_col)
    bar_order = [cat for cat in ordered_bar_categories(bar_freq.index) if cat in bar_freq.index]
    bar_freq = bar_freq.loc[bar_order]
    bar_counts["Sort_Order"] = pd.Categorical(bar_counts["Bar_Category"], categories=bar_order, ordered=True)
    bar_counts = bar_counts.sort_values("Sort_Order").drop(columns=["Sort_Order"])
    bar_frequency_table = make_frequency_table(
        bar_filtered,
        "Bar_Category",
        args.haplogroup_col,
        category_order=bar_order,
        haplogroup_order=list(bar_freq.columns),
    )
    write_matrix(bar_freq, table_dir / "barplot_frequency_matrix.tsv", "Category")
    bar_frequency_table.to_csv(table_dir / "barplot_frequency_table.tsv", sep="\t", index=False, encoding="utf-8")
    bar_counts.to_csv(table_dir / "barplot_category_counts.tsv", sep="\t", index=False, encoding="utf-8")
    bar_filtered.to_csv(table_dir / "barplot_prepared_samples.tsv", sep="\t", index=False, encoding="utf-8")
    bar_excluded.to_csv(table_dir / "barplot_excluded_categories_lt20.tsv", sep="\t", index=False, encoding="utf-8")

    # Heatmap: new samples only, with Country == China.
    new_mask = work[args.new_sample_col].astype(str).str.upper().eq(args.new_sample_yes.upper())
    heatmap_base = work.loc[new_mask & work[args.country_col].eq(args.china_value)].dropna(
        subset=[args.haplogroup_col, "Population_Normalized", args.province_col]
    ).copy()
    heatmap_base["Population_Province"] = (
        heatmap_base["Population_Normalized"].astype(str) + "_" + heatmap_base[args.province_col].astype(str)
    )
    heatmap_base["Population"] = heatmap_base["Population_Normalized"]
    heatmap_base["Province"] = heatmap_base[args.province_col]
    heatmap_base.to_csv(table_dir / "heatmap_new_china_prepared_samples.tsv", sep="\t", index=False, encoding="utf-8")

    summary_rows = [
        {"Metric": "excel_total_rows", "Value": len(work)},
        {"Metric": "barplot_input_rows_after_required_fields", "Value": len(bar)},
        {"Metric": "barplot_china_rows_before_new_sample_filter", "Value": bar_china_before_new_sample_filter},
        {"Metric": "barplot_china_rows_after_new_sample_filter", "Value": bar_china_after_new_sample_filter},
        {
            "Metric": "barplot_china_manchu_kazakh_mongolian_public_rows_removed",
            "Value": bar_china_before_new_sample_filter - bar_china_after_new_sample_filter,
        },
        {"Metric": "barplot_rows_after_min_count", "Value": len(bar_filtered)},
        {"Metric": "barplot_categories_after_min_count", "Value": bar_filtered["Bar_Category"].nunique()},
        {"Metric": "heatmap_new_china_rows_before_min_count", "Value": len(heatmap_base)},
    ]

    for category_col in ["Population_Province", "Population", "Province"]:
        filtered, excluded = apply_min_count(heatmap_base, category_col, args.min_sample_count)
        counts = make_count_table(filtered, category_col)
        freq = make_frequency_matrix(filtered, category_col, args.haplogroup_col)
        zscore = zscore_by_row(freq)
        write_matrix(freq, table_dir / f"heatmap_{category_col}_frequency_matrix.tsv", category_col)
        write_matrix(zscore, table_dir / f"heatmap_{category_col}_zscore_matrix.tsv", category_col)
        counts.to_csv(table_dir / f"heatmap_{category_col}_category_counts.tsv", sep="\t", index=False, encoding="utf-8")
        excluded.to_csv(table_dir / f"heatmap_{category_col}_excluded_categories_lt20.tsv", sep="\t", index=False, encoding="utf-8")
        summary_rows.extend(
            [
                {"Metric": f"heatmap_{category_col}_rows_after_min_count", "Value": len(filtered)},
                {"Metric": f"heatmap_{category_col}_categories_after_min_count", "Value": filtered[category_col].nunique()},
            ]
        )

    pd.DataFrame(summary_rows).to_csv(report_dir / "summary.tsv", sep="\t", index=False, encoding="utf-8")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Build haplogroup frequency matrices and heatmap z-score matrices")
    parser.add_argument("--input-excel", required=True)
    parser.add_argument("--sheet", required=True)
    parser.add_argument("--haplogroup-col", required=True)
    parser.add_argument("--population-col", required=True)
    parser.add_argument("--province-col", required=True)
    parser.add_argument("--country-col", required=True)
    parser.add_argument("--new-sample-col", required=True)
    parser.add_argument("--new-sample-yes", required=True)
    parser.add_argument("--china-value", required=True)
    parser.add_argument("--min-sample-count", type=int, required=True)
    parser.add_argument("--output-table-dir", required=True)
    parser.add_argument("--output-report-dir", required=True)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    build_outputs(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
