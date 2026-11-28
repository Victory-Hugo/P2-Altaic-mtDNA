#!/usr/bin/env python3
"""
Step 3-3: prepare input data for R visualization scripts

Input:
  1. Three wide-format TSV files produced by Step 3-1 (Population_Province / Population / Province)
  2. Province coordinate lookup table (with Latitude / Longitude)
  3. Geographic category color table (color.tsv; may contain mixed delimiters)

Output:
  1. barplot_long.tsv - long-format data for R bar plots
     Columns: group_type | group_value | geo_category | n | proportion | Latitude | Longitude
  2. map_province_wide.tsv - province-level wide-format data for R maps
     Columns: Province | Latitude | Longitude | <geo_category columns with integer counts> | Size
  3. color_clean.tsv - cleaned tab-delimited color table
     Columns: geo_category | color
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd


# ─────────────────────────────────────────────
# Helper functions
# ─────────────────────────────────────────────

def load_color_tsv(color_path: str) -> pd.DataFrame:
    """
    Parse color.tsv with mixed delimiters (some rows use two spaces, others use tabs).
    Extract the category name and color from the final field that starts with #.
    Return a DataFrame with geo_category and color.
    """
    records = []
    with open(color_path, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line.strip():
                continue
            # Split at the final #xxxxxx field: category name on the left, color on the right.
            m = re.match(r"^(.*?)\s+(#[0-9a-fA-F]{3,6})\s*$", line)
            if m:
                records.append({"geo_category": m.group(1).strip(), "color": m.group(2)})
    return pd.DataFrame(records)


def build_province_latlon(province_tsv: str) -> dict[str, tuple[float, float]]:
    """
    Build a {province English alias -> (Latitude, Longitude)} mapping from the province coordinate lookup table.
    Use the province_english_alias column as the key.
    """
    df = pd.read_csv(province_tsv, sep="\t", encoding="utf-8")
    alias_col = "province_english_alias"
    prov_map: dict[str, tuple[float, float]] = {}
    for _, row in df.iterrows():
        key = str(row[alias_col]).strip()
        prov_map[key] = (float(row["Latitude"]), float(row["Longitude"]))
    return prov_map


def get_province_latlon(province_name: str, prov_map: dict) -> tuple[float | None, float | None]:
    """Look up coordinates by province name; return None if not found."""
    return prov_map.get(province_name, (None, None))


def wide_to_long(
    tsv_path: str,
    group_col: str,
    group_type_label: str,
    geo_cols: list[str],
    prov_map: dict,
) -> pd.DataFrame:
    """
    Convert a wide-format TSV to long format for R bar plots.

    Parameters:
      tsv_path        — wide-format TSV file path
      group_col       — grouping column name (Population / Province / Population_Province)
      group_type_label— label value for the group_type column
      geo_cols        — list of geographic category columns
      prov_map        — {province name -> (lat, lon)} mapping

    Return a long-format DataFrame with seven columns:
      group_type, group_value, geo_category, n, proportion, Latitude, Longitude
    """
    df = pd.read_csv(tsv_path, sep="\t", encoding="utf-8")
    records = []
    for _, row in df.iterrows():
        group_val = str(row[group_col])
        n_total = int(row["n_samples"])

        # Infer the province name for coordinate lookup.
        if group_col == "Province":
            prov_name = group_val
        elif group_col == "Population_Province":
            # Format: {Population}_{Province}; split at the first underscore.
            prov_name = group_val.split("_", 1)[1] if "_" in group_val else group_val
        else:
            # Population level: no fixed province, set to None.
            prov_name = None

        lat, lon = get_province_latlon(prov_name, prov_map) if prov_name else (None, None)

        for geo in geo_cols:
            prop = float(row.get(geo, 0.0))
            n_geo = round(n_total * prop)
            records.append({
                "group_type":   group_type_label,
                "group_value":  group_val,
                "geo_category": geo,
                "n":            n_geo,
                "proportion":   prop,
                "Latitude":     lat,
                "Longitude":    lon,
            })

    return pd.DataFrame(records)


def build_province_map_wide(
    province_tsv_path: str,
    geo_cols: list[str],
    prov_map: dict,
) -> pd.DataFrame:
    """
    Build province-level wide-format map data with coordinates and integer counts for each geographic category.

    Column order: Province, Latitude, Longitude, <geo_cols>, Size
    """
    df = pd.read_csv(province_tsv_path, sep="\t", encoding="utf-8")
    records = []
    for _, row in df.iterrows():
        prov = str(row["Province"])
        n_total = int(row["n_samples"])
        lat, lon = get_province_latlon(prov, prov_map)
        if lat is None or lon is None:
            print(f"  [WARNING] Province '{prov}' has no coordinates; skipping", flush=True)
            continue
        rec = {"Province": prov, "Latitude": lat, "Longitude": lon}
        for geo in geo_cols:
            prop = float(row.get(geo, 0.0))
            rec[geo] = round(n_total * prop)
        rec["Size"] = n_total
        records.append(rec)
    return pd.DataFrame(records)


# ─────────────────────────────────────────────
# Main workflow
# ─────────────────────────────────────────────

def run(
    input_table_dir: str,
    province_tsv: str,
    color_tsv: str,
    output_dir: str,
) -> int:
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    print("[3-3] Parsing color table...", flush=True)
    df_color = load_color_tsv(color_tsv)
    print(f"      Total {len(df_color)} geographic category colors", flush=True)
    color_out = out_dir / "color_clean.tsv"
    df_color.to_csv(color_out, sep="\t", index=False, encoding="utf-8")
    print(f"      Saved cleaned color table: {color_out}", flush=True)

    # Geographic category columns in color-table order.
    geo_cols = df_color["geo_category"].tolist()

    print("[3-3] Loading province coordinates...", flush=True)
    prov_map = build_province_latlon(province_tsv)
    print(f"      Total {len(prov_map)} province coordinate records", flush=True)

    in_dir = Path(input_table_dir)

    # ── long-format barplot data ──────────────────────────────
    print("[3-3] Generating long-format barplot data...", flush=True)
    dfs_long = []
    tasks = [
        ("geo_influence_by_population_province.tsv", "Population_Province", "Population_Province"),
        ("geo_influence_by_population.tsv",          "Population",          "Population"),
        ("geo_influence_by_province.tsv",            "Province",            "Province"),
    ]
    for fname, group_col, label in tasks:
        fpath = in_dir / fname
        if not fpath.exists():
            print(f"      Skipping (missing): {fpath}", flush=True)
            continue
        df_long = wide_to_long(str(fpath), group_col, label, geo_cols, prov_map)
        dfs_long.append(df_long)
        print(f"      [{label}] {len(df_long)} rows", flush=True)

    if dfs_long:
        barplot_long = pd.concat(dfs_long, ignore_index=True)
        barplot_out = out_dir / "barplot_long.tsv"
        barplot_long.to_csv(barplot_out, sep="\t", index=False, encoding="utf-8")
        print(f"      Saved: {barplot_out}", flush=True)

    # ── province-level wide-format map data ────────────────────────────
    print("[3-3] Generating province-level wide-format map data...", flush=True)
    prov_tsv_path = in_dir / "geo_influence_by_province.tsv"
    if prov_tsv_path.exists():
        df_map = build_province_map_wide(str(prov_tsv_path), geo_cols, prov_map)
        map_out = out_dir / "map_province_wide.tsv"
        df_map.to_csv(map_out, sep="\t", index=False, encoding="utf-8")
        print(f"      Saved: {map_out}（{len(df_map)} provinces）", flush=True)
    else:
        print("      Skipping: province-level TSV does not exist", flush=True)

    print("[3-3] Done.", flush=True)
    return 0


# ─────────────────────────────────────────────
# Dual module entry point
# ─────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Step 3-3: prepare long-format barplot data and wide-format map data for R visualization scripts"
    )
    p.add_argument("--input-table-dir", required=True,
                   help="Directory containing tables produced by Step 3-1")
    p.add_argument("--province-tsv", required=True,
                   help="Path to the province coordinate lookup TSV")
    p.add_argument("--color-tsv", required=True,
                   help="Path to the geographic category color TSV (color.tsv)")
    p.add_argument("--output-dir", required=True,
                   help="Output directory (append files directly when it matches input-table-dir)")
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return run(
        input_table_dir=args.input_table_dir,
        province_tsv=args.province_tsv,
        color_tsv=args.color_tsv,
        output_dir=args.output_dir,
    )


if __name__ == "__main__":
    raise SystemExit(main())
