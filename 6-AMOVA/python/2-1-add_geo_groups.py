"""
Add latitude and eco-region grouping columns to group_master.tsv for supplementary AMOVA analysis.

Adds four columns:
  Lat_Group_34N   — Binary grouping with 34°N as the threshold (North/South)
  Lat_Group_30N   — Binary grouping with 30°N as the threshold (North/South)
  Lat_Group_36N   — Binary grouping with 36°N as the threshold (North/South)
  Eco_Region3     — Three eco-region grouping (Northeast/NorthChina/South)

Usage:
  python 2-1-add_geo_groups.py \
    --input  input/group_master.tsv \
    --output input/group_master_extended.tsv
"""

import argparse
import logging
from pathlib import Path

import pandas as pd

log = logging.getLogger(__name__)

# ─────────────────────────────────────────────────────────────────────
# Province -> latitude center (approximate values, degrees north)
# Source: estimates from provincial administrative centers or province centroids
# ─────────────────────────────────────────────────────────────────────
_PROVINCE_LATITUDE: dict[str, float] = {
    # Northeast
    "Heilongjiang": 47.0,
    "Jilin":        44.0,
    "Liaoning":     41.0,
    # North China
    "Inner_Mongolia": 44.0,
    "Beijing":        40.0,
    "Tianjin":        39.0,
    "Hebei":          38.0,
    "Shanxi":         38.0,
    "Shandong":       36.0,
    "Gansu":          36.0,
    "Shaanxi":        35.0,
    "Henan":          34.0,
    "Ningxia":        37.0,
    "Xinjiang":       42.0,
    "Qinghai":        36.0,
    # East China / Central China
    "Jiangsu":  33.0,
    "Anhui":    32.0,
    "Hubei":    31.0,
    "Shanghai": 31.0,
    "Sichuan":  30.0,
    "Chongqing": 30.0,
    "Zhejiang": 29.0,
    "Jiangxi":  28.0,
    "Hunan":    27.0,
    "Fujian":   26.0,
    "Guizhou":  27.0,
    "Yunnan":   25.0,
    "Guangxi":  24.0,
    "Guangdong": 23.0,
    "Xizang_Autonomous_Region": 32.0,
    "Taiwan":   24.0,
    "Macau":    22.0,
}

# ─────────────────────────────────────────────────────────────────────
# Eco-region definitions based only on province
#   Northeast  — Heilongjiang, Jilin, and Liaoning
#   NorthChina — Inner Mongolia, North China, and Northwest China
#   South      — Provinces and regions south of the Qinling Mountains
# ─────────────────────────────────────────────────────────────────────
_NORTHEAST_PROVS  = {"Heilongjiang", "Jilin", "Liaoning"}
_NORTHCHINA_PROVS = {
    "Inner_Mongolia", "Beijing", "Tianjin", "Hebei",
    "Shanxi", "Shandong", "Shaanxi", "Gansu",
    "Henan", "Ningxia", "Qinghai", "Xinjiang",
}
_SOUTH_PROVS = {
    "Jiangsu", "Anhui", "Hubei", "Shanghai", "Sichuan", "Chongqing",
    "Zhejiang", "Jiangxi", "Hunan", "Fujian", "Guizhou", "Yunnan",
    "Guangxi", "Guangdong", "Xizang_Autonomous_Region", "Taiwan", "Macau",
}


def _assign_lat_group(lat: float, threshold: float) -> str:
    """Return 'North' or 'South' based on a latitude threshold."""
    return "North" if lat >= threshold else "South"


def _assign_eco_region(province: str) -> str | None:
    """Return the eco-region label for a province name."""
    if province in _NORTHEAST_PROVS:
        return "Northeast"
    if province in _NORTHCHINA_PROVS:
        return "NorthChina"
    if province in _SOUTH_PROVS:
        return "South"
    return None


# ─────────────────────────────────────────────────────────────────────
# Core business functions
# ─────────────────────────────────────────────────────────────────────

def run(input_path: str, output_path: str) -> dict:
    """
    Read group_master.tsv, add geographic extension columns, and write group_master_extended.tsv.

    Args:
        input_path  — Input group_master.tsv path
        output_path — Output group_master_extended.tsv path

    Returns:
        Statistics dictionary with value-distribution summaries for the new columns
    """
    log.info("Reading grouping file: %s", input_path)
    df = pd.read_csv(input_path, sep="\t", dtype=str)
    n_before = len(df)
    log.info("Read %d rows", n_before)

    if "Province" not in df.columns:
        raise ValueError(f"Input file is missing the 'Province' column: {input_path}")

    # Map latitude
    df["_lat"] = df["Province"].map(_PROVINCE_LATITUDE)
    n_missing_lat = df["_lat"].isna().sum()
    if n_missing_lat > 0:
        missing = df.loc[df["_lat"].isna(), "Province"].unique()
        log.warning("The following provinces have no latitude mapping (%d samples will be marked as NaN): %s",
                    n_missing_lat, list(missing))

    # Add latitude-grouping columns
    df["Lat_Group_34N"] = df["_lat"].apply(
        lambda x: _assign_lat_group(x, 34.0) if pd.notna(x) else None
    )
    df["Lat_Group_30N"] = df["_lat"].apply(
        lambda x: _assign_lat_group(x, 30.0) if pd.notna(x) else None
    )
    df["Lat_Group_36N"] = df["_lat"].apply(
        lambda x: _assign_lat_group(x, 36.0) if pd.notna(x) else None
    )

    # Add eco-region column
    df["Eco_Region3"] = df["Province"].map(_assign_eco_region)
    n_missing_eco = df["Eco_Region3"].isna().sum()
    if n_missing_eco > 0:
        log.warning("Samples without a matched eco-region: %d", n_missing_eco)

    # Remove helper column
    df = df.drop(columns=["_lat"])

    # Write output
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_path, sep="\t", index=False)
    log.info("Wrote extended file: %s (%d rows, %d columns)", output_path, len(df), df.shape[1])

    # Summary statistics
    stats: dict = {"n_rows": len(df), "n_cols": df.shape[1]}
    for col in ["Lat_Group_34N", "Lat_Group_30N", "Lat_Group_36N", "Eco_Region3"]:
        vc = df[col].value_counts(dropna=False).to_dict()
        stats[f"{col}_dist"] = {str(k): int(v) for k, v in vc.items()}
        log.info("%-20s distribution: %s", col, stats[f"{col}_dist"])

    return stats


# ─────────────────────────────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Add latitude and eco-region grouping columns to group_master.tsv"
    )
    p.add_argument("--input",  required=True, help="Input group_master.tsv path")
    p.add_argument("--output", required=True, help="Output group_master_extended.tsv path")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    args = build_parser().parse_args(argv)
    run(input_path=args.input, output_path=args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
