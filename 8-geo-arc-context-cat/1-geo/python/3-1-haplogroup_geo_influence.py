#!/usr/bin/env python3
"""
Step 3-1: compute the degree of geographic-source haplogroup influence on each population
          among new samples from the current study

Inputs:
  1. haplogroup_primary_geo.tsv  — primary geographic category for each haplogroup (second column)
  2. mtDNA_Altaic.xlsx (sheet=Modern_mtDNA_Summary) — only rows where New_Sample_ThisStudy==YES

Outputs (three grouping dimensions):
  - geo_influence_by_population_province.tsv
  - geo_influence_by_population.tsv
  - geo_influence_by_province.tsv

  Each output file contains the following columns:
    <group_col> | n_samples | <geo1> | <geo2> | ... | unmapped_count | unmapped_prop
  where geo columns are the proportion of that category in the population's samples (0 to 1).

Filtering rule: populations with sample count < min_population_size are excluded from output.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


# ─────────────────────────────────────────────
# Core computation functions
# ─────────────────────────────────────────────

def load_hap_geo_map(primary_geo_tsv: str) -> dict[str, str]:
    """
    Read the haplogroup primary geographic category table and build a
    {haplogroup -> geographic category} mapping using primary_geo_category (second column).
    """
    df = pd.read_csv(primary_geo_tsv, sep="\t", encoding="utf-8")
    # Columns: haplogroup, primary_geo_category, ...
    hap_col = df.columns[0]
    geo_col = "primary_geo_category"
    hap_geo = dict(zip(df[hap_col].astype(str), df[geo_col].astype(str)))
    return hap_geo


def load_new_samples(
    excel_path: str,
    sheet_name: str,
    new_sample_col: str,
    new_sample_val: str,
) -> pd.DataFrame:
    """
    Read the Excel file and filter for new samples from the current study.
    Returns a DataFrame with Haplogroup, Population, Province, and Population_Province columns.
    """
    df = pd.read_excel(excel_path, sheet_name=sheet_name)
    # Filter for new samples
    mask = df[new_sample_col].astype(str).str.strip() == new_sample_val
    df_new = df[mask].copy()
    print(f"[3-1] Total new samples: {len(df_new)}", flush=True)
    return df_new


def compute_geo_influence(
    df: pd.DataFrame,
    hap_geo_map: dict[str, str],
    group_col: str,
    min_population_size: int,
    geo_categories: list[str],
) -> pd.DataFrame:
    """
    Compute the proportion of influence from haplogroups of different geographic origins
    on each population, for the specified grouping dimension.

    Parameters:
      df                  — new sample DataFrame (with Haplogroup and grouping columns)
      hap_geo_map         — {haplogroup -> geographic category}
      group_col           — grouping column name (Population / Province / Population_Province)
      min_population_size — minimum sample count threshold
      geo_categories      — list of geographic categories (determines column order)

    Returns:
      DataFrame with populations as rows and geographic source proportions plus metadata as columns.
    """
    # Assign geographic category to each sample
    df = df.copy()
    df["_geo"] = df["Haplogroup"].astype(str).map(hap_geo_map)

    records = []
    for group_val, grp in df.groupby(group_col):
        n = len(grp)
        if n < min_population_size:
            continue

        # Count samples in each geographic category.
        geo_counts = grp["_geo"].value_counts(dropna=True)
        unmapped_count = grp["_geo"].isna().sum() + (grp["_geo"] == "nan").sum()

        row: dict = {group_col: group_val, "n_samples": n}
        for geo in geo_categories:
            cnt = geo_counts.get(geo, 0)
            row[geo] = round(cnt / n, 6)
        row["unmapped_count"] = unmapped_count
        row["unmapped_prop"] = round(unmapped_count / n, 6)
        records.append(row)

    if not records:
        return pd.DataFrame()

    result = pd.DataFrame(records)
    # Sort by northern East Asia proportion in descending order for easier visualization
    sort_col = "northern East Asia" if "northern East Asia" in result.columns else geo_categories[0]
    result = result.sort_values(sort_col, ascending=False).reset_index(drop=True)
    return result


# ─────────────────────────────────────────────
# Main workflow
# ─────────────────────────────────────────────

def run(
    primary_geo_tsv: str,
    altaic_excel: str,
    altaic_sheet: str,
    new_sample_col: str,
    new_sample_val: str,
    output_dir: str,
    min_population_size: int,
) -> int:
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    print("[3-1] Reading haplogroup geographic category table...", flush=True)
    hap_geo_map = load_hap_geo_map(primary_geo_tsv)
    print(f"      Total haplogroups with geographic category: {len(hap_geo_map)}", flush=True)

    # Infer all geographic categories from mapping values, arranged in predefined order
    defined_geo_order = [
        "northern East Asia",
        "southern East Asia",
        "eastern Siberia",
        "western Siberia",
        "Qinghai-Xizang Plateau",
        "Southeast Asia",
        "South Asia",
        "Near East",
        "Europe",
    ]
    # Keep only actually observed categories (maintaining predefined order)
    observed_geos = set(hap_geo_map.values()) - {"nan", "None", ""}
    geo_categories = [g for g in defined_geo_order if g in observed_geos]
    # Append categories not in the predefined list at the end
    extra_geos = sorted(observed_geos - set(defined_geo_order))
    geo_categories.extend(extra_geos)
    print(f"      Geographic categories: {geo_categories}", flush=True)

    print("[3-1] Reading new sample data...", flush=True)
    df_new = load_new_samples(altaic_excel, altaic_sheet, new_sample_col, new_sample_val)

    # Three grouping dimensions
    group_cols = ["Population_Province", "Population", "Province"]
    output_names = [
        "geo_influence_by_population_province.tsv",
        "geo_influence_by_population.tsv",
        "geo_influence_by_province.tsv",
    ]

    for group_col, out_name in zip(group_cols, output_names):
        print(f"[3-1] Computing grouping [{group_col}]...", flush=True)
        result = compute_geo_influence(
            df_new, hap_geo_map, group_col, min_population_size, geo_categories
        )
        if result.empty:
            print(f"      Warning: [{group_col}] no populations meeting criteria (sample count >= {min_population_size})", flush=True)
            continue
        out_path = out_dir / out_name
        result.to_csv(out_path, sep="\t", index=False, encoding="utf-8")
        print(f"      Saved {out_path} ({len(result)} populations)", flush=True)

    print("[3-1] Done.", flush=True)
    return 0


# ─────────────────────────────────────────────
# Dual module entry point
# ─────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Step 3-1: compute the degree of geographic-source haplogroup influence on each population"
    )
    p.add_argument("--primary-geo-tsv", required=True,
                   help="Path to haplogroup_primary_geo.tsv")
    p.add_argument("--altaic-excel", required=True,
                   help="Path to mtDNA_Altaic.xlsx")
    p.add_argument("--altaic-sheet", required=True,
                   help="Worksheet name to read")
    p.add_argument("--new-sample-col", required=True,
                   help="Column name identifying new samples (e.g., New_Sample_ThisStudy)")
    p.add_argument("--new-sample-val", required=True,
                   help="Identifier value for new samples (e.g., YES)")
    p.add_argument("--output-dir", required=True,
                   help="Table output directory")
    p.add_argument("--min-population-size", type=int, default=20,
                   help="Minimum population sample count threshold (default: 20)")
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return run(
        primary_geo_tsv=args.primary_geo_tsv,
        altaic_excel=args.altaic_excel,
        altaic_sheet=args.altaic_sheet,
        new_sample_col=args.new_sample_col,
        new_sample_val=args.new_sample_val,
        output_dir=args.output_dir,
        min_population_size=args.min_population_size,
    )


if __name__ == "__main__":
    raise SystemExit(main())
