"""
1-3-top20_by_difference.py
From frequency comparison results, select the Top N haplogroups per comparison group
ranked by absolute frequency difference in descending order, and output a new TSV.

Usage example:
  python python/1-3-top20_by_difference.py \
      --input output/1-haplogroup_comparison/1-table/haplogroup_comparison.tsv \
      --output output/1-haplogroup_comparison/1-table/haplogroup_comparison_top20.tsv \
      --top-n 20
"""

import argparse
import logging

import pandas as pd

log = logging.getLogger(__name__)


def run(input_path: str, output_path: str, top_n: int = 20) -> int:
    """
    Select Top N haplogroups per comparison group by absolute frequency difference (descending)
    and output filtered TSV.

    Returns:
        0 for success, non-zero for failure.
    """
    log.info("Reading comparison results: %s", input_path)
    try:
        df = pd.read_csv(input_path, sep="\t", encoding="utf-8")
    except Exception as e:
        log.error("Failed to read file: %s", e)
        return 1

    log.info("Original row count: %d", len(df))

    # Compute absolute frequency difference (used for sorting)
    df["Freq_Diff_Abs"] = (df["Frequency_Group1"] - df["Frequency_Group2"]).abs()

    # Group by comparison pair and select Top N from each
    result = (
        df.groupby(["Group1", "Group2"], sort=False)
        .apply(lambda g: g.nlargest(top_n, "Freq_Diff_Abs"), include_groups=False)
        .reset_index(level=[0, 1])
        .reset_index(drop=True)
    )

    # Preserve original column order in output, append Freq_Diff_Abs
    result = result.sort_values(["Group1", "Group2", "Freq_Diff_Abs"], ascending=[True, True, False])

    result.to_csv(output_path, sep="\t", index=False, encoding="utf-8")

    log.info("Top%d selection results saved: %s (%d rows)", top_n, output_path, len(result))

    # Brief display of Top 3 per group
    for (g1, g2), grp in result.groupby(["Group1", "Group2"], sort=False):
        top3 = grp.head(3)[["Haplogroup", "Frequency_Group1", "Frequency_Group2", "Freq_Diff_Abs", "P_value"]]
        log.info(
            "%s vs %s Top3:\n%s",
            g1, g2,
            top3.to_string(index=False),
        )

    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Select Top N haplogroups per comparison group by absolute frequency difference and output new TSV."
    )
    p.add_argument("--input", required=True, help="Full comparison results TSV path")
    p.add_argument("--output", required=True, help="Output Top N results TSV path")
    p.add_argument("--top-n", type=int, default=20, help="Number of Top N entries to retain per group (default: 20)")
    return p


def main(argv=None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    parser = build_parser()
    args = parser.parse_args(argv)
    return run(input_path=args.input, output_path=args.output, top_n=args.top_n)


if __name__ == "__main__":
    raise SystemExit(main())
