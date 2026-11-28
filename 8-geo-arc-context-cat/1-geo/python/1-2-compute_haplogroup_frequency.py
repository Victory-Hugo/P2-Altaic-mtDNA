#!/usr/bin/env python3
"""
Step 1-2: compute the frequency distribution of each haplogroup across geographic categories
          based on the merged sample table

Decision note on whether to include descendant haplogroups:
  Yes: when computing the geographic distribution of haplogroup H, include all samples
       annotated as descendants of H (H, H1, H2, Ha, ...).
  Rationale: high-order haplogroups (e.g., A, C, D) have few directly annotated samples;
             including descendants more accurately reflects the geographic distribution of the clade.
  Implementation: build ancestor→descendants mapping from the phylogenetic tree JSON,
                  traversing level by level.

Note on frequency calculation strategies:
  This script outputs three frequency metrics simultaneously:
  1. Sample-level frequency (sample_freq): count(H in G) / sum_G count(H in G).
     Affected by sampling bias: Chinese samples far outnumber Siberian samples,
     biasing results toward high-sample regions.
  2. Within-category proportion (within_geo_rate): count(H in G) / total_samples_in_G.
     Eliminates sampling bias: in regions with few samples but high haplogroup concentration
     (e.g., C4a1a in eastern Siberia) this gives the correct high proportion.
     This is the primary classification metric used by primary_geo_category.
  3. Population mean frequency (pop_mean_freq): mean of within-population frequencies
     across all populations in each region (auxiliary metric, included for reference).

Outputs:
  - haplogroup_geo_frequency.tsv: full wide-format table with all three frequency metrics
  - haplogroup_primary_geo.tsv: primary geographic category for each haplogroup (based on within_geo_rate)
  - haplogroup_frequency_summary.txt: statistical summary report
"""

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd


def build_descendant_map(phylotree_path: str) -> dict[str, set[str]]:
    """
    Build a {ancestor haplogroup -> {all descendant haplogroups}} mapping from the
    phylogenetic tree JSON. Each haplogroup's lineage field contains the complete path
    from root to that node, which is used to infer ancestor relationships in reverse.
    """
    with open(phylotree_path, encoding="utf-8") as f:
        data = json.load(f)
    haps_dict = data["haplogroups"]  # {haplogroup name -> {level, lineage, parent, ...}}

    # descendants[ancestor] = set of all descendant haplogroup names
    descendants: dict[str, set[str]] = defaultdict(set)

    for hap_name, hap_info in haps_dict.items():
        lineage = hap_info.get("lineage", [])
        # lineage runs from root to the current node; the node itself is the last element
        # each ancestor in the lineage is an ancestor of this haplogroup;
        # add this haplogroup to all ancestors' descendant sets
        for ancestor in lineage:
            if ancestor != hap_name:
                descendants[ancestor].add(hap_name)
        # each haplogroup also includes itself
        descendants[hap_name].add(hap_name)

    return dict(descendants)


def build_population_index(df_valid: pd.DataFrame) -> dict:
    """
    Build population-level index data structures for population-level frequency calculation.

    Returns:
      pop_geo_map: {population -> geo_category}
      pop_total:   {population -> total sample count in that population}
      pop_hap_cnt: {population -> {haplogroup -> sample count for that haplogroup in the population}}
    """
    pop_geo_map: dict[str, str] = {}
    pop_total: dict[str, int] = defaultdict(int)
    pop_hap_cnt: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))

    for _, row in df_valid.iterrows():
        pop = str(row["population"]) if pd.notna(row.get("population")) else ""
        geo = row["geo_category"]
        hap = row["haplogroup"]

        # each population maps to a unique geographic category
        if pop and pop not in ("nan", ""):
            pop_geo_map[pop] = geo
            pop_total[pop] += 1
            pop_hap_cnt[pop][hap] += 1

    return pop_geo_map, dict(pop_total), {k: dict(v) for k, v in pop_hap_cnt.items()}


def compute_population_level_freq(
    relevant_haps: set[str],
    pop_geo_map: dict[str, str],
    pop_total: dict[str, int],
    pop_hap_cnt: dict[str, dict[str, int]],
    all_geo_cats: list[str],
) -> dict[str, float]:
    """
    Population-level frequency: for each geographic category, compute the mean frequency
    of the haplogroup (including descendants) across all populations within that category.
    Eliminates the sampling bias caused by the oversized Chinese Mofang dataset.

    Calculation method:
      For each population p in geographic category G:
        pop_freq(p) = sum(count(h in p) for h in relevant_haps) / pop_total(p)
      cat_mean_freq(G) = mean(pop_freq(p) for p in G)
    """
    # Collect the frequency of the haplogroup set for each population, grouped by geographic category
    geo_pop_freqs: dict[str, list[float]] = defaultdict(list)

    for pop, geo in pop_geo_map.items():
        if geo not in all_geo_cats:
            continue
        total_in_pop = pop_total.get(pop, 0)
        if total_in_pop == 0:
            continue
        hap_counts = pop_hap_cnt.get(pop, {})
        count_hap = sum(hap_counts.get(h, 0) for h in relevant_haps)
        geo_pop_freqs[geo].append(count_hap / total_in_pop)

    # Compute mean for each geographic category
    result: dict[str, float] = {}
    for geo in all_geo_cats:
        freqs = geo_pop_freqs.get(geo, [])
        result[geo] = sum(freqs) / len(freqs) if freqs else 0.0

    return result


def compute_frequencies(
    df: pd.DataFrame,
    observed_haps: list[str],
    descendant_map: dict[str, set[str]],
    include_descendants: bool,
    min_sample_count: int,
    all_geo_cats: list[str],
    geo_total_samples: dict[str, int],
    min_geo_samples_for_primary: int = 200,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compute three frequency metrics for each haplogroup across geographic categories.

    Primary classification metric: within_geo_rate = count(H in G) / total_samples_in_G
      Eliminates sampling bias: Siberia has few samples but C4a1a is highly concentrated there,
      and is correctly classified as eastern Siberia.
    min_geo_samples_for_primary: minimum category sample count for primary classification.
      Categories with too few samples (e.g., western Siberia with only 13) have inflated
      within_geo_rate and should be excluded.

    Parameters:
      df: merged sample table with haplogroup, geo_category, and population columns
      observed_haps: list of haplogroups actually present in the dataset
      descendant_map: ancestor -> descendant set mapping (from phylogenetic tree)
      include_descendants: whether to include descendant haplogroups
      min_sample_count: minimum haplogroup sample count threshold; haplogroups below this
                        are still retained but flagged
      all_geo_cats: all geographic categories (ensures consistent output column order)
      geo_total_samples: {geo_category -> total sample count in that category}
      min_geo_samples_for_primary: minimum sample count for geographic categories used in
                                   primary classification (default 200)

    Returns:
      freq_df: wide-format frequency table (count + sample_freq + within_geo_rate + pop_mean_freq)
      primary_df: primary geographic category table for each haplogroup
                  (based on within_geo_rate, restricted to sufficiently large categories)
    """
    # Keep only samples with a geographic category assigned
    df_valid = df[df["geo_category"].notna()].copy()

    # Build sample-level index: {haplogroup -> {geo_category -> sample count}}
    hap_geo_counts: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for _, row in df_valid.iterrows():
        hap_geo_counts[row["haplogroup"]][row["geo_category"]] += 1

    # Build population-level index (for auxiliary metric)
    pop_geo_map, pop_total, pop_hap_cnt = build_population_index(df_valid)

    # Set of all observed haplogroups (used for descendant filtering)
    all_observed_set = set(observed_haps)

    records_freq = []
    records_primary = []

    for hap in observed_haps:
        if include_descendants and hap in descendant_map:
            relevant_haps = descendant_map[hap] & all_observed_set
        else:
            relevant_haps = {hap}

        # Sample-level aggregate counts (number of samples containing this haplogroup in each geographic category)
        sample_counts: dict[str, int] = defaultdict(int)
        for rh in relevant_haps:
            for geo, cnt in hap_geo_counts.get(rh, {}).items():
                sample_counts[geo] += cnt

        total_samples = sum(sample_counts.values())
        if total_samples == 0:
            continue

        # Population mean frequency (auxiliary metric)
        pop_mean_freqs = compute_population_level_freq(
            relevant_haps, pop_geo_map, pop_total, pop_hap_cnt, all_geo_cats
        )

        # Build frequency row (three metrics)
        row = {"haplogroup": hap, "total_samples": total_samples}
        within_geo_rates: dict[str, float] = {}
        for geo in all_geo_cats:
            cnt = sample_counts.get(geo, 0)
            geo_total = geo_total_samples.get(geo, 1)  # avoid division by zero
            within_rate = cnt / geo_total               # within-category proportion (primary classification metric)
            row[f"count_{geo}"] = cnt
            row[f"sample_freq_{geo}"] = round(cnt / total_samples, 6)
            row[f"within_geo_rate_{geo}"] = round(within_rate, 8)
            row[f"pop_mean_freq_{geo}"] = round(pop_mean_freqs.get(geo, 0.0), 6)
            within_geo_rates[geo] = within_rate
        row["below_min_threshold"] = total_samples < min_sample_count
        records_freq.append(row)

        # Primary geographic category: based on within_geo_rate, considering only sufficiently large categories.
        # Filter out categories with too few samples (e.g., western Siberia with only 13)
        # to avoid inflated within_geo_rate values.
        eligible_geos = {
            geo: rate for geo, rate in within_geo_rates.items()
            if geo_total_samples.get(geo, 0) >= min_geo_samples_for_primary
        }
        if eligible_geos:
            primary_geo = max(eligible_geos, key=eligible_geos.get)
            primary_within_rate = eligible_geos[primary_geo]
        else:
            primary_geo = max(sample_counts, key=sample_counts.get)
            primary_within_rate = within_geo_rates.get(primary_geo, 0.0)

        # Sample-level primary category (for comparison)
        primary_geo_sample = max(sample_counts, key=sample_counts.get)
        primary_sample_freq = sample_counts[primary_geo_sample] / total_samples

        records_primary.append({
            "haplogroup": hap,
            "primary_geo_category": primary_geo,
            "primary_within_geo_rate": round(primary_within_rate, 8),
            "primary_geo_by_sample": primary_geo_sample,
            "primary_sample_freq": round(primary_sample_freq, 6),
            "total_samples": total_samples,
            "below_min_threshold": total_samples < min_sample_count,
            "included_descendants": include_descendants,
        })

    freq_df = pd.DataFrame(records_freq)
    primary_df = pd.DataFrame(records_primary)
    return freq_df, primary_df


def run(
    merged_tsv: str,
    phylotree_json: str,
    output_freq_tsv: str,
    output_primary_tsv: str,
    report_txt: str,
    include_descendants: bool,
    min_sample_count: int,
    min_geo_samples_for_primary: int = 200,
) -> int:
    print("[1-2] Reading merged sample table...", flush=True)
    df = pd.read_csv(merged_tsv, sep="\t", encoding="utf-8", low_memory=False)
    print(f"      Total samples: {len(df)}, with geographic category: {df['geo_category'].notna().sum()}", flush=True)

    print("[1-2] Reading phylogenetic tree...", flush=True)
    descendant_map = build_descendant_map(phylotree_json)
    print(f"      Haplogroup count in phylogenetic tree: {len(descendant_map)}", flush=True)

    # Collect all valid geographic categories (sorted by sample count for easier reading)
    geo_cat_counts = df["geo_category"].value_counts(dropna=True)
    all_geo_cats = geo_cat_counts.index.tolist()
    geo_total_samples = geo_cat_counts.to_dict()  # {geo_cat -> total sample count}

    # Collect haplogroups present in the dataset
    valid_haps = (
        df[df["haplogroup"].notna() & (df["haplogroup"] != "nan") & (df["haplogroup"] != "-")]
        ["haplogroup"].unique().tolist()
    )
    print(f"      Unique haplogroup count in dataset: {len(valid_haps)}", flush=True)
    print(f"      Sample count per geographic category: {geo_total_samples}", flush=True)

    print(f"[1-2] Computing haplogroup frequencies (include_descendants={include_descendants})...", flush=True)
    freq_df, primary_df = compute_frequencies(
        df, valid_haps, descendant_map, include_descendants, min_sample_count,
        all_geo_cats, geo_total_samples,
        min_geo_samples_for_primary=min_geo_samples_for_primary,
    )
    print(f"      Frequency computation complete, valid haplogroup count: {len(freq_df)}", flush=True)

    # Save outputs
    Path(output_freq_tsv).parent.mkdir(parents=True, exist_ok=True)
    freq_df.to_csv(output_freq_tsv, sep="\t", index=False, encoding="utf-8")
    print(f"[1-2] Frequency distribution table saved: {output_freq_tsv}", flush=True)

    Path(output_primary_tsv).parent.mkdir(parents=True, exist_ok=True)
    primary_df.to_csv(output_primary_tsv, sep="\t", index=False, encoding="utf-8")
    print(f"[1-2] Primary geographic category table saved: {output_primary_tsv}", flush=True)

    # Generate report
    Path(report_txt).parent.mkdir(parents=True, exist_ok=True)
    _write_report(primary_df, all_geo_cats, min_sample_count, include_descendants, report_txt)
    print(f"[1-2] Report saved: {report_txt}", flush=True)

    return 0


def _write_report(
    primary_df: pd.DataFrame,
    all_geo_cats: list[str],
    min_sample_count: int,
    include_descendants: bool,
    report_path: str,
):
    """Generate haplogroup frequency analysis summary report."""
    lines = []
    lines.append("=" * 60)
    lines.append("mtDNA Haplogroup Geographic Category Assignment Report")
    lines.append("=" * 60)
    lines.append(f"\nParameters: include_descendants={include_descendants}, min_sample_count={min_sample_count}")
    lines.append(f"Total haplogroups analyzed: {len(primary_df)}")
    below = primary_df["below_min_threshold"].sum()
    lines.append(f"Haplogroups below minimum sample threshold ({min_sample_count}): {below}")

    lines.append("\n--- Haplogroup count assigned as primary category per geographic category (based on within_geo_rate) ---")
    cat_counts = primary_df["primary_geo_category"].value_counts()
    for cat, cnt in cat_counts.items():
        lines.append(f"  {cat}: {cnt} haplogroups")

    lines.append("\n--- Haplogroup count assigned as primary category per geographic category (based on sample_freq, for reference) ---")
    cat_counts_sample = primary_df["primary_geo_by_sample"].value_counts()
    for cat, cnt in cat_counts_sample.items():
        lines.append(f"  {cat}: {cnt} haplogroups")

    lines.append("\n--- All geographic categories (sorted by sample count, descending) ---")
    for cat in all_geo_cats:
        lines.append(f"  {cat}")

    lines.append(
        "\n--- Frequency strategy notes ---\n"
        "primary_geo_category: determined based on within-category proportion (within_geo_rate).\n"
        "  within_geo_rate(H, G) = count(H in G) / total_samples_in_G\n"
        "  Eliminates sampling bias: Siberia has few samples but C4a1a is concentrated there,\n"
        "  and is correctly classified as eastern Siberia.\n"
        "primary_geo_by_sample: result based on sample-level frequency, provided for reference\n"
        "  (more strongly affected by sampling bias).\n"
        "Note: haplogroups with low sample counts (below_min_threshold=True) have less robust classification."
    )

    Path(report_path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Step 1-2: compute the frequency distribution of haplogroups across geographic categories"
    )
    p.add_argument("--merged-tsv", required=True, help="Path to merged sample TSV output from step 1-1")
    p.add_argument("--phylotree-json", required=True, help="Path to phylogenetic tree JSON")
    p.add_argument("--output-freq-tsv", required=True, help="Output path for frequency distribution TSV")
    p.add_argument("--output-primary-tsv", required=True, help="Output path for primary geographic category TSV")
    p.add_argument("--report-txt", required=True, help="Output report path")
    p.add_argument(
        "--include-descendants",
        action="store_true",
        default=True,
        help="Include descendant haplogroups when computing frequencies (enabled by default)",
    )
    p.add_argument(
        "--no-descendants",
        dest="include_descendants",
        action="store_false",
        help="Disable inclusion of descendant haplogroups",
    )
    p.add_argument(
        "--min-sample-count",
        type=int,
        default=3,
        help="Minimum sample count threshold; haplogroups below this value are still output but flagged with below_min_threshold=True (default: 3)",
    )
    p.add_argument(
        "--min-geo-samples-for-primary",
        type=int,
        default=200,
        help="Minimum sample count for geographic categories used in primary classification (default: 200); categories that are too small have unreliable within_geo_rate values",
    )
    return p


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return run(
        merged_tsv=args.merged_tsv,
        phylotree_json=args.phylotree_json,
        output_freq_tsv=args.output_freq_tsv,
        output_primary_tsv=args.output_primary_tsv,
        report_txt=args.report_txt,
        include_descendants=args.include_descendants,
        min_sample_count=args.min_sample_count,
        min_geo_samples_for_primary=args.min_geo_samples_for_primary,
    )


if __name__ == "__main__":
    raise SystemExit(main())
