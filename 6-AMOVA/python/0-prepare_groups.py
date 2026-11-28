"""
Prepare the sample grouping file (group_master.tsv) required for AMOVA analysis.

Integrates sample ethnic and geographic grouping information from Excel metadata
and a province classification table, producing a wide-format TSV shared by all AMOVA scenarios.

Output columns:
  ID                   — VCF sample ID
  Population_Province  — Small population identifier (e.g., Mongolian_Xinjiang)
  Population           — Ethnic large-group (Mongolian / Manchu / Kazakh)
  Province             — Standardized administrative province name
  South_North_Qinling  — Qinling-Huaihe line north-south (South / North)
  Three_Step_Topo      — Three-step topography (First / Second / Third)
  South_North_Yangtze  — Yangtze River north-south (South / North)

Usage:
  python 0-prepare_groups.py \
    --vcf       data/input_chrM.vcf.gz \
    --excel     /path/to/data/metadata.xlsx \
    --province-table  meta/province_classification.tsv \
    --output    input/group_master.tsv
"""

import argparse
import logging
from pathlib import Path

import pandas as pd
import pysam

log = logging.getLogger(__name__)

# Column names required from the province classification table (referenced by column name after pandas read)
_ALIAS_COL    = "Province_English_Alias"
_STD_COL      = "Province_English_Standard"
_QINLING_COL  = "South_North(Qinling-Huaihe)"
_YANGTZE_COL  = "South_North(Yangtze)"
# Three-step topography has two identically named columns; take the one containing English labels
_TOPO_COL_ZH  = "Three_Step_Topo"   # Reading produces "Three_Step_Topo" and "Three_Step_Topo.1"; take ".1"


# ──────────────────────────────────────────────────────────────────────
# Helper functions
# ──────────────────────────────────────────────────────────────────────

def _read_vcf_samples(vcf_path: str) -> list:
    """Extract sample ID list from VCF file header."""
    with pysam.VariantFile(vcf_path, "r") as vcf:
        return list(vcf.header.samples)


def _build_province_map(province_table: str) -> pd.DataFrame:
    """
    Read the province classification table and build an alias-to-geographic-grouping mapping DataFrame.

    Returns columns: alias, Province, South_North_Qinling, Three_Step_Topo, South_North_Yangtze
    """
    df = pd.read_csv(province_table, sep="\t", dtype=str)

    # Three-step topography has two identically named columns; pandas auto-renames them
    # Take the column containing the topography labels
    topo_col = "Three_Step_Topo.1" if "Three_Step_Topo.1" in df.columns else "Three_Step_Topo"

    result = pd.DataFrame({
        "alias":               df[_ALIAS_COL].str.strip(),
        "Province":            df[_STD_COL].str.strip(),
        "South_North_Qinling": df[_QINLING_COL].str.strip(),
        "Three_Step_Topo":     df[topo_col].str.strip(),
        "South_North_Yangtze": df[_YANGTZE_COL].str.strip(),
    }).dropna(subset=["alias"])

    return result


# ──────────────────────────────────────────────────────────────────────
# Core business functions
# ──────────────────────────────────────────────────────────────────────

def run(
    vcf_path: str,
    excel_path: str,
    province_table: str,
    output_path: str,
    excel_sheet: str = "Modern_mtDNA_Summary",
    study_col: str = "This_Study",
    study_val: str = "YES",
) -> dict:
    """
    Integrate metadata and generate group_master.tsv.

    Args:
        vcf_path       — Input VCF file path
        excel_path     — Excel metadata file path
        province_table — Province classification table TSV path
        output_path    — Output TSV path
        excel_sheet    — Excel worksheet name
        study_col      — This-study flag column name
        study_val      — This-study flag value

    Returns:
        Statistics dictionary containing n_vcf, n_matched, n_unmatched_province, etc.
    """
    # ── 1. Read VCF sample list ──────────────────────────────────────────
    log.info("Reading VCF sample list: %s", vcf_path)
    vcf_samples = _read_vcf_samples(vcf_path)
    vcf_set = set(vcf_samples)
    log.info("VCF sample count: %d", len(vcf_samples))

    # ── 2. Read Excel metadata, filter samples in this study ───────────────────────
    log.info("Reading Excel: %s (worksheet: %s)", excel_path, excel_sheet)
    xl = pd.read_excel(excel_path, sheet_name=excel_sheet, dtype=str)
    xl_study = xl[xl[study_col].str.strip() == study_val].copy()
    log.info("Excel this-study sample count: %d", len(xl_study))

    # ── 3. Cross-match with VCF ──────────────────────────────────────────
    xl_study = xl_study[xl_study["ID"].isin(vcf_set)].copy()
    n_matched = len(xl_study)
    n_unmatched_vcf = len(vcf_set) - n_matched
    log.info("VCF and Excel matched sample count: %d (unmatched in VCF: %d)",
             n_matched, n_unmatched_vcf)
    if n_unmatched_vcf > 0:
        unmatched = vcf_set - set(xl_study["ID"])
        log.warning("The following VCF samples do not appear in Excel (first 10 listed): %s",
                    list(unmatched)[:10])

    # ── 4. Read province classification table, build alias-to-geographic-grouping mapping ─────────────────────
    log.info("Reading province classification table: %s", province_table)
    prov_map = _build_province_map(province_table)
    # Use alias as key, take the first record for each alias
    alias_to_geo = (
        prov_map
        .drop_duplicates(subset=["alias"])
        .set_index("alias")
        [["Province", "South_North_Qinling", "Three_Step_Topo", "South_North_Yangtze"]]
    )
    log.info("Province alias entry count: %d", len(alias_to_geo))

    # ── 5. Merge sample Province with alias table ──────────────────────────
    # Province column values in Excel (e.g., "Xinjiang") are compared directly with alias column
    # Use merge to avoid conflicts with existing Province column in xl_study
    xl_study = xl_study.copy()
    xl_study["_province_raw"] = xl_study["Province"].str.strip()
    geo_lookup = alias_to_geo.reset_index()   # columns: alias, Province, ...
    merged = xl_study.merge(
        geo_lookup.rename(columns={"alias": "_province_raw", "Province": "_Province_std"}),
        on="_province_raw",
        how="left",
    )

    n_unmatched_prov = merged["_Province_std"].isna().sum()
    if n_unmatched_prov > 0:
        missing_provs = merged.loc[merged["_Province_std"].isna(), "_province_raw"].unique()
        log.warning(
            "The following %d Province values were not found in the province classification table; corresponding samples will be excluded: %s",
            len(missing_provs), list(missing_provs)
        )
        merged = merged[merged["_Province_std"].notna()].copy()

    n_final = len(merged)
    log.info("Final retained sample count: %d (excluded due to province mismatch: %d)",
             n_final, n_matched - n_final)

    # ── 6. Organize output columns ─────────────────────────────────────────────────
    out = pd.DataFrame({
        "ID":                  merged["ID"].values,
        "Population_Province": merged["Population_Province"].str.strip().values,
        "Population":          merged["Population"].str.strip().values,
        "Province":            merged["_Province_std"].values,
        "South_North_Qinling": merged["South_North_Qinling"].values,
        "Three_Step_Topo":     merged["Three_Step_Topo"].values,
        "South_North_Yangtze": merged["South_North_Yangtze"].values,
    })

    # ── 7. Write output ───────────────────────────────────────────────────
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output_path, sep="\t", index=False)
    log.info("Written group_master.tsv: %s (%d rows)", output_path, n_final)

    # Simple statistics summary
    stats = {
        "n_vcf":                  len(vcf_samples),
        "n_excel_study":          len(xl_study) + (n_matched - len(xl_study)),
        "n_matched":              n_matched,
        "n_unmatched_vcf":        n_unmatched_vcf,
        "n_unmatched_province":   n_matched - n_final,
        "n_final":                n_final,
        "n_population_province":  int(out["Population_Province"].nunique()),
        "n_population":           int(out["Population"].nunique()),
        "n_province":             int(out["Province"].nunique()),
        "n_qinling_groups":       int(out["South_North_Qinling"].nunique()),
        "n_yangtze_groups":       int(out["South_North_Yangtze"].nunique()),
        "n_topo_groups":          int(out["Three_Step_Topo"].nunique()),
    }
    log.info("Statistics summary: %s", stats)
    return stats


# ──────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Integrate VCF samples with Excel metadata to generate AMOVA grouping file group_master.tsv"
    )
    p.add_argument("--vcf", required=True,
                   help="Input VCF file path (supports .gz)")
    p.add_argument("--excel", required=True,
                   help="Excel metadata file path")
    p.add_argument("--province-table", required=True,
                   help="Province classification table TSV file path (meta/province_classification.tsv)")
    p.add_argument("--output", required=True,
                   help="Output TSV file path (input/group_master.tsv)")
    p.add_argument("--excel-sheet", default="Modern_mtDNA_Summary",
                   help="Excel worksheet name (default: Modern_mtDNA_Summary)")
    p.add_argument("--study-col", default="This_Study",
                   help="This-study flag column name (default: This_Study)")
    p.add_argument("--study-val", default="YES",
                   help="This-study flag value (default: YES)")
    return p


def main(argv=None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    args = build_parser().parse_args(argv)
    run(
        vcf_path=args.vcf,
        excel_path=args.excel,
        province_table=args.province_table,
        output_path=args.output,
        excel_sheet=args.excel_sheet,
        study_col=args.study_col,
        study_val=args.study_val,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
