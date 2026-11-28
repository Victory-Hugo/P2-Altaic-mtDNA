"""
1-4-clade_frequency_comparison.py
Clade-inclusive haplogroup frequency comparison (based on Phylotree JSON).

For each haplogroup X, count the samples in both groups that belong to the clade of X
(X itself and all its descendants). Descendant relationships are determined using the
lineage field of each node in phylotree_index_withacc_v17.2.json:
  Y is a descendant of X  <=>  X is in Y's lineage list

Usage example:
  python python/1-4-clade_frequency_comparison.py \\
      --input      temp/1-haplogroup_comparison/groups_data.tsv \\
      --phylotree  meta/phylotree_index_withacc_v17.2.json \\
      --output     output/1-haplogroup_comparison/1-table/haplogroup_comparison_clade.tsv
"""

import argparse
import json
import logging

import numpy as np
import pandas as pd
from scipy import stats

log = logging.getLogger(__name__)

COMPARISONS = [
    ("北方满族", "南方满族"),
    ("满族",     "蒙古族"),
    ("满族",     "哈萨克族"),
    ("蒙古族",   "哈萨克族"),
]

MANCHU_SUBGROUPS = {"北方满族", "南方满族"}


def _load_lineage_map(phylotree_path: str) -> dict[str, set[str]]:
    """
    Load the phylotree JSON and return a {haplogroup: set(lineage)} mapping.
    The lineage includes the node itself and all its ancestors.
    """
    with open(phylotree_path, encoding="utf-8") as f:
        data = json.load(f)
    hap_data = data["haplogroups"]
    lineage_map: dict[str, set[str]] = {}
    for hap, info in hap_data.items():
        lineage_map[hap] = set(info.get("lineage", []))
    log.info("Phylotree loaded, total %d nodes", len(lineage_map))
    return lineage_map


def _build_clade_map(
    union_haps: list[str],
    lineage_map: dict[str, set[str]],
) -> dict[str, set[str]]:
    """
    For each haplogroup X in the union of both groups, find all descendants (including X itself)
    within the union:
      Y in clade(X)  <=>  X in lineage(Y)
    Only haplogroups recorded in the phylotree participate in descendant determination;
    haplogroups not in the tree are treated as containing only themselves.
    """
    clade_map: dict[str, set[str]] = {}
    for anc in union_haps:
        descendants = set()
        for hap in union_haps:
            if hap in lineage_map:
                if anc in lineage_map[hap]:  # anc is in hap's ancestor chain
                    descendants.add(hap)
            else:
                if hap == anc:  # not in tree; contains only itself
                    descendants.add(hap)
        clade_map[anc] = descendants
    return clade_map


def _get_group_data(df: pd.DataFrame, group_name: str) -> pd.DataFrame:
    if group_name == "满族":
        return df[df["Group"].isin(MANCHU_SUBGROUPS)]
    return df[df["Group"] == group_name]


def _select_test(contingency: list[list[int]]) -> tuple[float, str]:
    table = np.array(contingency, dtype=float)
    if table[:, 0].sum() == 0 or table[:, 1].sum() == 0:
        return np.nan, "NA"
    try:
        _, _, _, expected = stats.chi2_contingency(table)
        expected_min = expected.min()
    except Exception:
        expected_min = 0
    if expected_min < 5:
        _, p = stats.fisher_exact(table)
        return float(p), "Fisher"
    else:
        _, p, _, _ = stats.chi2_contingency(table)
        return float(p), "Chi2"


def run(input_path: str, phylotree_path: str, output_path: str) -> int:
    import os
    os.makedirs(os.path.dirname(os.path.abspath(output_path)), exist_ok=True)

    lineage_map = _load_lineage_map(phylotree_path)

    log.info("Reading grouped data: %s", input_path)
    try:
        df = pd.read_csv(input_path, sep="\t", encoding="utf-8", dtype=str)
    except Exception as e:
        log.error("Failed to read: %s", e)
        return 1

    log.info("Row count: %d", len(df))
    log.info("Groups:\n%s", df["Group"].value_counts().to_string())

    # Report haplogroups absent from the phylotree
    all_data_haps = set(df["Haplogroup"].unique())
    not_in_tree = all_data_haps - set(lineage_map.keys())
    if not_in_tree:
        log.warning("Haplogroups not in phylotree (%d): %s",
                    len(not_in_tree), sorted(not_in_tree)[:20])

    results = []

    for g1_name, g2_name in COMPARISONS:
        g1 = _get_group_data(df, g1_name)
        g2 = _get_group_data(df, g2_name)
        n1, n2 = len(g1), len(g2)

        if n1 == 0 or n2 == 0:
            log.warning("Skipping %s vs %s (n=0)", g1_name, g2_name)
            continue

        log.info("Comparing %s (n=%d) vs %s (n=%d)", g1_name, n1, g2_name, n2)

        union_haps = sorted(
            set(g1["Haplogroup"].unique()) | set(g2["Haplogroup"].unique())
        )

        # Build descendant mapping based on phylotree
        clade_map = _build_clade_map(union_haps, lineage_map)

        g1_counts = g1["Haplogroup"].value_counts().to_dict()
        g2_counts = g2["Haplogroup"].value_counts().to_dict()

        for hap in union_haps:
            c1 = sum(g1_counts.get(d, 0) for d in clade_map[hap])
            c2 = sum(g2_counts.get(d, 0) for d in clade_map[hap])

            freq1 = c1 / n1
            freq2 = c2 / n2

            contingency = [
                [int(c1), int(n1 - c1)],
                [int(c2), int(n2 - c2)],
            ]
            p_val, method = _select_test(contingency)

            results.append({
                "Group1":           g1_name,
                "Group2":           g2_name,
                "Haplogroup":       hap,
                "Frequency_Group1": round(freq1, 6),
                "Frequency_Group2": round(freq2, 6),
                "P_value":          p_val,
                "Count":            int(c1 + c2),
                "Test_method":      method,
                "N_Group1":         int(n1),
                "N_Group2":         int(n2),
                "Count_Group1":     int(c1),
                "Count_Group2":     int(c2),
            })

        log.info("  -> Done, tested %d haplogroups", len(union_haps))

    if not results:
        log.error("No comparison results")
        return 1

    result_df = pd.DataFrame(results).sort_values(["Group1", "Group2", "P_value"])
    result_df.to_csv(output_path, sep="\t", index=False, encoding="utf-8")
    log.info("Output: %s (%d rows)", output_path, len(result_df))
    log.info("Significant differences (P<0.05): %d / %d", (result_df["P_value"] < 0.05).sum(), len(result_df))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Clade-inclusive haplogroup pairwise frequency comparison (based on Phylotree)")
    p.add_argument("--input",     required=True, help="Grouped intermediate TSV path")
    p.add_argument("--phylotree", required=True, help="Phylotree JSON path")
    p.add_argument("--output",    required=True, help="Output TSV path")
    return p


def main(argv=None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    args = build_parser().parse_args(argv)
    return run(
        input_path=args.input,
        phylotree_path=args.phylotree,
        output_path=args.output,
    )


if __name__ == "__main__":
    raise SystemExit(main())
