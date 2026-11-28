#!/usr/bin/env python3
"""
Step 1-1: Merge two mtDNA datasets and assign a geographic category to each sample

Inputs:
  - mtDNA_Altaic.xlsx (sheet: Modern_mtDNA_Summary)
  - Mofang_frequency_data.xlsx (sheet: Mofang_frequency_data)
  - province_classification_table.tsv (China provinces classified as north/south of the Qinling-Huaihe line)

Outputs:
  - merged_samples_with_geo.tsv: all samples with standardized fields and geographic categories
  - geo_assignment_report.txt: geographic assignment statistics and explanation of unassigned samples
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


# ===================================================================
# Country/region → geographic category mapping table
# Covers the 9 required categories and extends to non-East Asian regions
# ===================================================================
COUNTRY_GEO_MAP = {
    # East Asia (non-China, including Hong Kong / Macau / Taiwan when recorded separately)
    "Japan": "northern East Asia",
    "SouthKorea": "northern East Asia",
    "NorthKorea": "northern East Asia",
    "Mongolia": "northern East Asia",
    "Hongkong": "southern East Asia",   # Hong Kong, south of the Qinling-Huaihe line
    "Macau": "southern East Asia",      # Macau, south of the Qinling-Huaihe line
    "Taiwan": "southern East Asia",     # Taiwan, south of the Qinling-Huaihe line
    # Central Asia (outside the original 9 categories; added as Central Asia)
    "Kazakhstan": "Central Asia",
    "Uzbekistan": "Central Asia",
    "Tajikistan": "Central Asia",
    "Kyrgyzstan": "Central Asia",
    "Turkmenistan": "Central Asia",
    # South Asia
    "India": "South Asia",
    "Pakistan": "South Asia",
    "Nepal": "South Asia",
    "Bangladesh": "South Asia",
    "Bengal": "South Asia",
    "Afghanistan": "South Asia",
    "SriLanka": "South Asia",
    "Sri_Lanka": "South Asia",
    # Southeast Asia
    "Vietnam": "Southeast Asia",
    "Thailand": "Southeast Asia",
    "Myanmar": "Southeast Asia",
    "Cambodia": "Southeast Asia",
    "Laos": "Southeast Asia",
    "Philippines": "Southeast Asia",
    "Malaysia": "Southeast Asia",
    "Indonesia": "Southeast Asia",
    "Singapore": "Southeast Asia",
    "Brunei": "Southeast Asia",
    # Near East
    "Iran": "Near East",
    "Iraq": "Near East",
    "Syria": "Near East",
    "Jordan": "Near East",
    "Israel": "Near East",
    "Palestine": "Near East",
    "Yemen": "Near East",
    "Turkey": "Near East",
    "Kuwait": "Near East",
    "Saudi_Arabia": "Near East",
    "SaudiArabia": "Near East",
    "Lebanon": "Near East",
    "Cyprus": "Near East",
    # Western Eurasia
    "Armenia": "Western Eurasia",
    "Austria": "Western Eurasia",
    "Azerbaijan": "Western Eurasia",
    "Belarus": "Western Eurasia",
    "Czech_Republic": "Western Eurasia",
    "Denmark": "Western Eurasia",
    "Finland": "Western Eurasia",
    "France": "Western Eurasia",
    "Georgia": "Western Eurasia",
    "Germany": "Western Eurasia",
    "Greece": "Western Eurasia",
    "Hungary": "Western Eurasia",
    "Italy": "Western Eurasia",
    "Poland": "Western Eurasia",
    "Portugal": "Western Eurasia",
    "Serbia": "Western Eurasia",
    "Slovakia": "Western Eurasia",
    "Spain": "Western Eurasia",
    "Switzerland": "Western Eurasia",
    "Ukraine": "Western Eurasia",
    "United_Kingdom": "Western Eurasia",
    "England": "Western Eurasia",
    "Albania": "Western Eurasia",
    "Belgium": "Western Eurasia",
    "Ireland": "Western Eurasia",
    "Lithuania": "Western Eurasia",
    "Luxembourg": "Western Eurasia",
    "Netherlands": "Western Eurasia",
    "Norway": "Western Eurasia",
    "Romania": "Western Eurasia",
    "Sweden": "Western Eurasia",
    # Africa (outside the original 9 categories; added as Africa)
    "Algeria": "Africa",
    "Central_African_Republic": "Africa",
    "Democratic_Republic_of_the_Congo": "Africa",
    "Kenya": "Africa",
    # Madagascar: geographically in Africa, but ~50% of ancestry derives from Southeast Asia (Austronesian migration);
    # its mtDNA haplogroup spectrum is dominated by Southeast Asian types (B4a, M7, etc.), hence classified as Southeast Asia
    "Madagascar": "Southeast Asia",
    "Namibia": "Africa",
    "Nigeria": "Africa",
    "Senegal": "Africa",
    "South_Africa": "Africa",
    "Angola": "Africa",
    "Congo": "Africa",
    "Guinea": "Africa",
    "Morocco": "Africa",
    "Tanzania": "Africa",
    # Americas (outside the original 9 categories; added as Americas)
    "USA": "Americas",
    "United_States": "Americas",
    "Canada": "Americas",
    "Mexico": "Americas",
    "Colombia": "Americas",
    "Puerto_Rico": "Americas",
    "Bolivia": "Americas",
    "Brazil": "Americas",
    "Chile": "Americas",
    "Peru": "Americas",
    "Argentina": "Americas",
    "Ecuador": "Americas",
    "Nicaragua": "Americas",
    "Uruguay": "Americas",
    "Haiti": "Americas",
    # Oceania (outside the original 9 categories; added as Oceania)
    "PapuaNewGuinea": "Oceania",
    "Papua_New_Guinea": "Oceania",
    "Nauru": "Oceania",
    "Kiribati": "Oceania",
    "Fiji": "Oceania",
    "Australia": "Oceania",
    "Samoa": "Oceania",
    "Palau": "Oceania",
}

# Russia province/region → geographic category mapping
# Siberia east-west boundary follows the Yenisei River (~90°E); European Russia west of 60°E is classified as Western Eurasia
RUSSIA_PROVINCE_MAP = {
    "AltaiRepublic": "eastern Siberia",        # Altai Republic, Altai mountain region
    "Berezovka": "western Siberia",            # Berezovka, typically in western Siberia
    "ChukotkaAutonomousOkrug": "eastern Siberia",  # Chukotka Autonomous Okrug
    "Chukotskiy": "eastern Siberia",           # Chukotka
    "KamchatkaKrai": "eastern Siberia",        # Kamchatka Krai
    "KhabarovskKrai": "eastern Siberia",       # Khabarovsk Krai
    "Kizhi": "Western Eurasia",                # Kizhi Island, located in Karelia (European Russia)
    "Moscow": "Western Eurasia",               # Moscow, European Russia
    "SakhaRepublic": "eastern Siberia",        # Sakha (Yakutia) Republic
    "SakhalinOblast": "eastern Siberia",       # Sakhalin Oblast
    "BuryatRepublic": "eastern Siberia",       # Buryat Republic
    "IrkutskOblast": "eastern Siberia",        # Irkutsk Oblast
    "TransbaikalKrai": "eastern Siberia",      # Transbaikal Krai
    "TuvaRepublic": "eastern Siberia",         # Tuva Republic
    "KhakassiaRepublic": "eastern Siberia",    # Khakassia Republic
    "KrasnoyarskKrai": "eastern Siberia",      # Krasnoyarsk Krai (spans east and west)
    "OmskOblast": "western Siberia",           # Omsk Oblast
    "TomskOblast": "western Siberia",          # Tomsk Oblast
    "NovosibirskOblast": "western Siberia",    # Novosibirsk Oblast
    "TyumenOblast": "western Siberia",         # Tyumen Oblast
}

# Chinese provinces that are always classified as Qinghai-Xizang Plateau regardless of the Qinling-Huaihe classification
QINGHAI_XIZANG_PROVINCES = {
    "Xizang", "Tibet", "Xizang Autonomous Region", "XizangAutonomousRegion",
    "Xizang_Autonomous_Region", "XizangAutonomousRegion", "Tibet Autonomous Region",
    "Qinghai",
}


def load_province_table(tsv_path: str) -> dict:
    """
    Read the province classification table and return a mapping
    {province English name -> 'northern East Asia' / 'southern East Asia' / 'Qinghai-Xizang Plateau'}.
    """
    df = pd.read_csv(tsv_path, sep="\t", encoding="utf-8")
    mapping = {}
    for _, row in df.iterrows():
        prov_alias = str(row.get("province_english_alias", "")).strip()
        direction = str(row.get("South_North(Qinling-Huaihe)", "")).strip()
        # Qinghai-Xizang Plateau provinces: finer classification marked as High, or included in the special set
        fine_class = str(row.get("fine_classification_FANG_JGS_2017", "")).strip()

        if prov_alias in QINGHAI_XIZANG_PROVINCES or fine_class == "High":
            geo_cat = "Qinghai-Xizang Plateau"
        elif direction == "North":
            geo_cat = "northern East Asia"
        elif direction == "South":
            geo_cat = "southern East Asia"
        else:
            geo_cat = None

        if prov_alias and geo_cat:
            mapping[prov_alias] = geo_cat
    return mapping


def assign_geo_russia(province: str, longitude) -> str:
    """
    Assign a geographic category based on the Russian province name or longitude.
    Longitude < 60°E → Western Eurasia; 60-90°E → western Siberia; >= 90°E → eastern Siberia.
    """
    if province and province in RUSSIA_PROVINCE_MAP:
        return RUSSIA_PROVINCE_MAP[province]
    # Fall back to longitude
    try:
        lon = float(longitude)
        if lon < 60:
            return "Western Eurasia"
        elif lon < 90:
            return "western Siberia"
        else:
            return "eastern Siberia"
    except (TypeError, ValueError):
        return None


def assign_geo_china_by_latlon(latitude, longitude) -> str:
    """
    Estimate the geographic category for a Chinese sample from latitude/longitude
    when province information is missing.
    Qinghai-Xizang Plateau: roughly 75-103°E longitude, 26-37°N latitude.
    Qinling-Huaihe line: approximately 33-34°N, simplified to 34°N as the dividing boundary.
    """
    try:
        lat = float(latitude)
        lon = float(longitude)
    except (TypeError, ValueError):
        return None
    # Qinghai-Xizang Plateau (approximate extent): 75-103°E, 26-37°N
    if 75 <= lon <= 103 and 26 <= lat <= 37:
        return "Qinghai-Xizang Plateau"
    if lat >= 34:
        return "northern East Asia"
    else:
        return "southern East Asia"


def assign_geo_china(province_eng: str, province_map: dict, latitude=None, longitude=None) -> str:
    """
    Assign a geographic category based on the Chinese province English name
    (special provinces take priority, then the mapping table is consulted).
    Falls back to lat/lon estimation when the province name cannot be matched
    (e.g., when only "China" is recorded).
    """
    if not province_eng:
        return assign_geo_china_by_latlon(latitude, longitude)
    prov = str(province_eng).strip()
    if prov in QINGHAI_XIZANG_PROVINCES:
        return "Qinghai-Xizang Plateau"
    result = province_map.get(prov, None)
    if result is None and prov in ("China", "nan", ""):
        # Province field only records country name; fall back to lat/lon
        return assign_geo_china_by_latlon(latitude, longitude)
    return result


def assign_geo(country: str, province_eng: str, longitude, province_map: dict, latitude=None) -> str:
    """
    Unified geographic category assignment entry point.
    Priority: country-specific handler > general country mapping table.
    """
    if not country:
        return None
    country = str(country).strip()

    if country == "China":
        return assign_geo_china(province_eng, province_map, latitude=latitude, longitude=longitude)
    elif country == "Russia":
        return assign_geo_russia(province_eng, longitude)
    else:
        return COUNTRY_GEO_MAP.get(country, None)


def load_altaic_data(excel_path: str, sheet_name: str) -> pd.DataFrame:
    """
    Read mtDNA_Altaic.xlsx, extract and standardize the required columns.
    Returns standard columns: sample_id, haplogroup, population, country, province_eng, latitude, longitude, source
    """
    df = pd.read_excel(excel_path, sheet_name=sheet_name, engine="openpyxl")
    out = pd.DataFrame()
    out["sample_id"] = df["ID"].astype(str)
    out["haplogroup"] = df["Haplogroup"].astype(str).str.strip()
    # Population_Province is finer-grained than Population (includes province info) and serves as the population identifier
    out["population"] = df["Population_Province"].astype(str).str.strip()
    out["country"] = df["Country"].astype(str).str.strip()
    out["province_eng"] = df["Province"].astype(str).str.strip()
    out["latitude"] = pd.to_numeric(df["Latitude"], errors="coerce")
    out["longitude"] = pd.to_numeric(df["Longitude"], errors="coerce")
    out["source"] = "Altaic"
    return out


def load_mofang_data(excel_path: str, sheet_name: str) -> pd.DataFrame:
    """
    Read Mofang_frequency_data.xlsx, extract and standardize the required columns.
    For overseas samples, the Province_Eng field stores the country name and must be treated as country.
    Returns standard columns: sample_id, haplogroup, population, country, province_eng, latitude, longitude, source
    """
    df = pd.read_excel(excel_path, sheet_name=sheet_name, engine="openpyxl")
    out = pd.DataFrame()
    out["sample_id"] = df["ID"].astype(str)
    out["haplogroup"] = df["Haplogroup"].astype(str).str.strip()
    # Population_Province serves as the population identifier (e.g., Han_Zhejiang, Han_Beijing)
    out["population"] = df["Population_Province"].astype(str).str.strip()
    out["source"] = "Mofang"
    out["latitude"] = pd.to_numeric(df["Latitude"], errors="coerce")
    out["longitude"] = pd.to_numeric(df["Longitude"], errors="coerce")

    # For overseas samples: Province_Eng stores the country name and is used as country
    raw_country = df["Country"].astype(str).str.strip()
    raw_prov_eng = df["Province_Eng"].astype(str).str.strip()

    countries = []
    provinces = []
    for c, p in zip(raw_country, raw_prov_eng):
        if c == "Oversea":
            countries.append(p)   # Province_Eng is the overseas country name
            provinces.append("")
        else:
            countries.append(c)   # domestic samples: country = China
            provinces.append(p)   # Province_Eng is the province English name
    out["country"] = countries
    out["province_eng"] = provinces
    return out


def run(
    altaic_excel: str,
    altaic_sheet: str,
    mofang_excel: str,
    mofang_sheet: str,
    province_tsv: str,
    output_tsv: str,
    report_txt: str,
) -> int:
    """
    Main logic: load, merge, assign geographic categories, and save.
    """
    print("[1-1] Reading province classification table...", flush=True)
    province_map = load_province_table(province_tsv)
    print(f"      Loaded {len(province_map)} province mappings", flush=True)

    print("[1-1] Reading Altaic mtDNA data...", flush=True)
    df_altaic = load_altaic_data(altaic_excel, altaic_sheet)
    print(f"      Sample count: {len(df_altaic)}", flush=True)

    print("[1-1] Reading Mofang frequency data...", flush=True)
    df_mofang = load_mofang_data(mofang_excel, mofang_sheet)
    # Remove samples with missing or placeholder haplogroups
    df_mofang = df_mofang[~df_mofang["haplogroup"].isin(["nan", "-", ""])]
    print(f"      Valid sample count: {len(df_mofang)}", flush=True)

    print("[1-1] Merging two datasets...", flush=True)
    df = pd.concat([df_altaic, df_mofang], ignore_index=True)
    print(f"      Total samples after merge: {len(df)}", flush=True)

    print("[1-1] Assigning geographic categories...", flush=True)
    df["geo_category"] = df.apply(
        lambda r: assign_geo(
            r["country"], r["province_eng"], r["longitude"], province_map,
            latitude=r["latitude"],
        ),
        axis=1,
    )

    # Summarize geographic assignment results
    assigned = df["geo_category"].notna().sum()
    unassigned = df["geo_category"].isna().sum()
    print(f"      Successfully assigned: {assigned}, unassigned: {unassigned}", flush=True)

    # Save merged result
    Path(output_tsv).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_tsv, sep="\t", index=False, encoding="utf-8")
    print(f"[1-1] Merged table saved: {output_tsv}", flush=True)

    # Generate report
    Path(report_txt).parent.mkdir(parents=True, exist_ok=True)
    _write_report(df, report_txt, unassigned)
    print(f"[1-1] Report saved: {report_txt}", flush=True)

    return 0


def _write_report(df: pd.DataFrame, report_path: str, unassigned_count: int):
    """Generate geographic assignment statistics report."""
    lines = []
    lines.append("=" * 60)
    lines.append("mtDNA Sample Geographic Category Assignment Report")
    lines.append("=" * 60)
    lines.append(f"\nTotal samples: {len(df)}")
    lines.append(f"Successfully assigned: {df['geo_category'].notna().sum()}")
    lines.append(f"Unassigned: {unassigned_count}")
    lines.append("\n--- Sample count per geographic category ---")
    cat_counts = df["geo_category"].value_counts(dropna=False)
    for cat, cnt in cat_counts.items():
        cat_label = cat if pd.notna(cat) else "Unassigned (None)"
        lines.append(f"  {cat_label}: {cnt}")

    # Country/province distribution of unassigned samples
    df_unassigned = df[df["geo_category"].isna()]
    if not df_unassigned.empty:
        lines.append("\n--- Country distribution of unassigned samples ---")
        unassigned_country = df_unassigned["country"].value_counts()
        for c, cnt in unassigned_country.items():
            lines.append(f"  {c}: {cnt}")
        lines.append("\n--- Reasons for failed assignment ---")
        lines.append(
            "The following situations prevent geographic category assignment:\n"
            "1. Province/country field is empty or 'nan'\n"
            "2. Country name not found in the mapping table (e.g., small countries outside study scope or special records)\n"
            "3. Chinese sample province names could not be matched in the province classification table (spelling differences, etc.)\n"
            "Recommendation: manually verify the above country/province names and supplement the mapping"
        )

    lines.append("\n--- Statistics by data source ---")
    source_cat = df.groupby(["source", "geo_category"], dropna=False).size().reset_index(name="count")
    for _, row in source_cat.iterrows():
        cat_label = row["geo_category"] if pd.notna(row["geo_category"]) else "Unassigned"
        lines.append(f"  {row['source']} | {cat_label}: {row['count']}")

    Path(report_path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Step 1-1: merge mtDNA data and assign a geographic category to each sample"
    )
    p.add_argument("--altaic-excel", required=True, help="Path to mtDNA_Altaic.xlsx")
    p.add_argument("--altaic-sheet", required=True, help="Worksheet name in mtDNA_Altaic.xlsx")
    p.add_argument("--mofang-excel", required=True, help="Path to Mofang_frequency_data.xlsx")
    p.add_argument("--mofang-sheet", required=True, help="Worksheet name in Mofang_frequency_data.xlsx")
    p.add_argument("--province-tsv", required=True, help="Path to province_classification_table.tsv")
    p.add_argument("--output-tsv", required=True, help="Output path for merged sample TSV")
    p.add_argument("--report-txt", required=True, help="Output path for geographic assignment report")
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return run(
        altaic_excel=args.altaic_excel,
        altaic_sheet=args.altaic_sheet,
        mofang_excel=args.mofang_excel,
        mofang_sheet=args.mofang_sheet,
        province_tsv=args.province_tsv,
        output_tsv=args.output_tsv,
        report_txt=args.report_txt,
    )


if __name__ == "__main__":
    raise SystemExit(main())
