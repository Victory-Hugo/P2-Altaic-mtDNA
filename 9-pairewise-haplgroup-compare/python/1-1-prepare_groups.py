"""
1-1-prepare_groups.py
Load Excel mtDNA data, filter new samples, group by ethnicity and province North-South
classification, and output intermediate TSV.

Usage example:
  python python/1-1-prepare_groups.py \
      --excel data/mtDNA_Altaic.xlsx \
      --province-tsv meta/province_classification.tsv \
      --output temp/1-haplogroup_comparison/groups_data.tsv \
      --sheet-name "Modern_mtDNA_Summary" \
      --new-sample-col "New_Sample_This_Study" \
      --new-sample-val "YES"
"""

import argparse
import logging
import sys

import pandas as pd

log = logging.getLogger(__name__)

# Keywords for each ethnic group in the Population column (case-insensitive)
ETHNIC_KEYWORDS = {
    "Manchu": "manchu",
    "Mongolian": "mongolian",
    "Kazakh": "kazakh",
}


def _build_province_map(province_tsv: str) -> dict:
    """
    Read the province classification table and build a mapping of province English name -> South_North.
    The province English name (alias) column may contain multiple aliases (space-separated),
    each of which is mapped individually.
    """
    df = pd.read_csv(province_tsv, sep="\t", encoding="utf-8")

    # Locate the North-South classification column
    sn_col = "South_North(Qinling-Huaihe)"
    alias_col = "Province_English_Alias"
    std_col = "Province_English_Standard"

    province_map = {}

    for _, row in df.iterrows():
        sn = str(row[sn_col]).strip()
        # Standard English name
        std_name = str(row[std_col]).strip()
        if std_name and std_name != "nan":
            province_map[std_name.lower()] = sn
        # All aliases (space-separated)
        aliases = str(row[alias_col]).strip()
        if aliases and aliases != "nan":
            for alias in aliases.split():
                province_map[alias.lower()] = sn

    return province_map


def _assign_group(pop_str: str, province_str: str, province_map: dict) -> str | None:
    """
    Return a group label based on the Population and Province fields.
    Manchu samples require additional North-South classification by province;
    Manchu samples that cannot be matched to a province are returned as None (excluded).
    """
    pop_lower = str(pop_str).lower()

    if ETHNIC_KEYWORDS["Mongolian"] in pop_lower:
        return "Mongolian"
    if ETHNIC_KEYWORDS["Kazakh"] in pop_lower:
        return "Kazakh"
    if ETHNIC_KEYWORDS["Manchu"] in pop_lower:
        prov_lower = str(province_str).lower().strip()
        sn = province_map.get(prov_lower)
        if sn is None:
            # Try matching after removing spaces
            prov_nospace = prov_lower.replace(" ", "")
            sn = province_map.get(prov_nospace)
        if sn == "North":
            return "北方Manchu"
        elif sn == "South":
            return "南方Manchu"
        else:
            log.warning("Manchu sample province cannot be matched to North-South classification: Province='%s'", province_str)
            return None
    return None


def run(
    excel: str,
    province_tsv: str,
    output: str,
    sheet_name: str = "Modern_mtDNA_Summary",
    new_sample_col: str = "New_Sample_This_Study",
    new_sample_val: str = "YES",
) -> int:
    """
    Main workflow: load, filter, group, and output intermediate TSV.

    Returns:
        0 for success, non-zero for failure.
    """
    log.info("Reading Excel: %s, sheet=%s", excel, sheet_name)
    try:
        df = pd.read_excel(excel, sheet_name=sheet_name, engine="openpyxl")
    except Exception as e:
        log.error("Failed to read Excel: %s", e)
        return 1

    log.info("Original row count: %d, column count: %d", len(df), len(df.columns))

    # Filter for new samples from this study
    if new_sample_col not in df.columns:
        log.error("Column '%s' not found. Available columns: %s", new_sample_col, df.columns.tolist())
        return 1
    df = df[df[new_sample_col].astype(str).str.upper() == new_sample_val.upper()].copy()
    log.info("Row count after filtering new samples: %d", len(df))

    # Check required columns
    for col in ("Population", "Province", "Haplogroup"):
        if col not in df.columns:
            log.error("Missing required column: '%s'", col)
            return 1

    # Build province North-South mapping
    log.info("Reading province classification table: %s", province_tsv)
    try:
        province_map = _build_province_map(province_tsv)
    except Exception as e:
        log.error("Failed to read province classification table: %s", e)
        return 1
    log.info("Province mapping entries: %d", len(province_map))

    # Assign group labels
    df["Group"] = df.apply(
        lambda row: _assign_group(row["Population"], row["Province"], province_map),
        axis=1,
    )

    # Summarize grouping results
    group_counts = df["Group"].value_counts(dropna=False)
    log.info("Group counts (NaN = excluded):\n%s", group_counts.to_string())

    # Exclude samples that could not be grouped
    n_excluded = df["Group"].isna().sum()
    if n_excluded > 0:
        log.warning("Excluding samples that could not be grouped: %d", n_excluded)
    df = df.dropna(subset=["Group"])

    # Keep only valid haplogroups (non-empty)
    df = df[df["Haplogroup"].notna() & (df["Haplogroup"].astype(str).str.strip() != "")]

    # Output intermediate file
    out_cols = ["ID", "Haplogroup", "Population", "Province", "Group"]
    # Fall back to index if ID column is absent
    out_cols_exist = [c for c in out_cols if c in df.columns]
    df[out_cols_exist].to_csv(output, sep="\t", index=False, encoding="utf-8")

    log.info("Intermediate data saved: %s (%d rows)", output, len(df))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Load mtDNA Excel data, filter new samples, group by ethnicity and province, and output intermediate TSV."
    )
    p.add_argument("--excel", required=True, help="Input Excel file path")
    p.add_argument("--province-tsv", required=True, help="Province North-South classification TSV file path")
    p.add_argument("--output", required=True, help="Output intermediate TSV file path")
    p.add_argument("--sheet-name", default="Modern_mtDNA_Summary", help="Excel sheet name")
    p.add_argument("--new-sample-col", default="New_Sample_This_Study", help="New sample marker column name")
    p.add_argument("--new-sample-val", default="YES", help="New sample marker value")
    return p


def main(argv=None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    parser = build_parser()
    args = parser.parse_args(argv)
    return run(
        excel=args.excel,
        province_tsv=args.province_tsv,
        output=args.output,
        sheet_name=args.sheet_name,
        new_sample_col=args.new_sample_col,
        new_sample_val=args.new_sample_val,
    )


if __name__ == "__main__":
    raise SystemExit(main())
