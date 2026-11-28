"""
1-2-frequency_comparison.py
Read grouped intermediate data, perform pairwise haplogroup frequency statistical tests
across four groups, and output results TSV.

Test selection logic:
  - Minimum expected frequency < 5 -> Fisher's exact test
  - Otherwise -> Chi-squared test

Usage example:
  python python/1-2-frequency_comparison.py \
      --input temp/1-haplogroup_comparison/groups_data.tsv \
      --output output/1-haplogroup_comparison/1-table/haplogroup_comparison.tsv
"""

import argparse
import logging
from itertools import product

import numpy as np
import pandas as pd
from scipy import stats

log = logging.getLogger(__name__)

# Pairwise comparisons across four groups
COMPARISONS = [
    ("NorthManchu", "SouthManchu"),
    ("Manchu", "Monglian"),
    ("Manchu", "Kazakh"),
    ("Monglian", "Kazakh"),
]

# Manchu = Northern Manchu + Southern Manchu, to be merged during grouping
MANCHU_SUBGROUPS = {"NorthManchu", "SouthManchu"}


def _get_group_data(df: pd.DataFrame, group_name: str) -> pd.DataFrame:
    """Retrieve data for a given group; Manchu is the combined Northern + Southern Manchu."""
    if group_name == "Manchu":
        return df[df["Group"].isin(MANCHU_SUBGROUPS)]
    return df[df["Group"] == group_name]


def _select_test(contingency: list[list[int]]) -> tuple[float, str]:
    """
    Select the test method based on expected frequencies; return (p_value, method_name).
    contingency: [[a, b], [c, d]]  2x2 contingency table
    """
    table = np.array(contingency, dtype=float)

    # If any column sums to zero (haplogroup absent or present in both groups), skip test
    if table[:, 0].sum() == 0 or table[:, 1].sum() == 0:
        return np.nan, "NA"

    # Compute expected frequencies to determine test method
    try:
        _, _, _, expected = stats.chi2_contingency(table)
        expected_min = expected.min()
    except Exception:
        expected_min = 0  # degenerate case: fall back to Fisher directly

    if expected_min < 5:
        _, p = stats.fisher_exact(table)
        method = "Fisher"
    else:
        _, p, _, _ = stats.chi2_contingency(table)
        method = "Chi2"

    return float(p), method


def run(input_path: str, output_path: str) -> int:
    """
    Main workflow: read grouped data, perform pairwise comparisons, and output results TSV.

    Returns:
        0 for success, non-zero for failure.
    """
    log.info("Reading grouped data: %s", input_path)
    try:
        df = pd.read_csv(input_path, sep="\t", encoding="utf-8", dtype=str)
    except Exception as e:
        log.error("Failed to read grouped data: %s", e)
        return 1

    log.info("Grouped data row count: %d", len(df))
    log.info("Group distribution:\n%s", df["Group"].value_counts().to_string())

    results = []

    for group1_name, group2_name in COMPARISONS:
        g1 = _get_group_data(df, group1_name)
        g2 = _get_group_data(df, group2_name)
        n1 = len(g1)
        n2 = len(g2)

        if n1 == 0 or n2 == 0:
            log.warning("Skipping comparison %s vs %s: sample size is 0 (n1=%d, n2=%d)", group1_name, group2_name, n1, n2)
            continue

        log.info("Comparing %s (n=%d) vs %s (n=%d)", group1_name, n1, group2_name, n2)

        # All haplogroups present in either group
        haps_g1 = set(g1["Haplogroup"].unique())
        haps_g2 = set(g2["Haplogroup"].unique())
        all_haplotypes = haps_g1 | haps_g2

        for hap in sorted(all_haplotypes):
            count_g1 = (g1["Haplogroup"] == hap).sum()
            count_g2 = (g2["Haplogroup"] == hap).sum()

            # Frequencies
            freq_g1 = count_g1 / n1 if n1 > 0 else 0.0
            freq_g2 = count_g2 / n2 if n2 > 0 else 0.0

            # 2x2 contingency table: [[has_H_G1, no_H_G1], [has_H_G2, no_H_G2]]
            contingency = [
                [int(count_g1), int(n1 - count_g1)],
                [int(count_g2), int(n2 - count_g2)],
            ]

            p_val, method = _select_test(contingency)

            results.append({
                "Group1": group1_name,
                "Group2": group2_name,
                "Haplogroup": hap,
                "Frequency_Group1": round(freq_g1, 6),
                "Frequency_Group2": round(freq_g2, 6),
                "P_value": p_val,
                "Count": int(count_g1 + count_g2),
                "Test_method": method,
                "N_Group1": n1,
                "N_Group2": n2,
                "Count_Group1": int(count_g1),
                "Count_Group2": int(count_g2),
            })

        log.info("  -> Done, tested %d haplogroups", len(all_haplotypes))

    if not results:
        log.error("No comparison results; please check grouped data")
        return 1

    result_df = pd.DataFrame(results)

    # Sort by Group1, Group2, P_value to facilitate review of significant differences
    result_df = result_df.sort_values(["Group1", "Group2", "P_value"])

    result_df.to_csv(output_path, sep="\t", index=False, encoding="utf-8")
    log.info("Results saved: %s (%d rows)", output_path, len(result_df))

    # Brief summary statistics
    sig_df = result_df[result_df["P_value"] < 0.05]
    log.info("Significantly different haplogroups (P<0.05): %d / %d", len(sig_df), len(result_df))

    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Perform pairwise haplogroup frequency statistical tests across four groups and output results TSV."
    )
    p.add_argument("--input", required=True, help="Grouped intermediate TSV file path")
    p.add_argument("--output", required=True, help="Output results TSV file path")
    return p


def main(argv=None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    parser = build_parser()
    args = parser.parse_args(argv)
    return run(input_path=args.input, output_path=args.output)


if __name__ == "__main__":
    raise SystemExit(main())
