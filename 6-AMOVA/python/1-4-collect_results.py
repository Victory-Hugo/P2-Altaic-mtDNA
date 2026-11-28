"""
Read AMOVA result TSVs for all scenarios and generate a Markdown table consistent with the expected Arlequin format.

Output format example:
  | Groupings | Number of Populations | Number of Groups | Among Groups |
  | Among Populations within Groups | Within Populations | P-Value | Other |
"""

import argparse
import logging
import math
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

log = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────────────
# Helper functions
# ──────────────────────────────────────────────────────────────────────

def _load_scenarios(scenarios_path: str) -> list[dict]:
    """Parse scenarios.yaml and return the list of scenarios."""
    with open(scenarios_path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    return cfg.get("scenarios", [])


def _fmt_pct(val: float, clamp_negative: bool = False) -> str:
    """
    Format percentage: 2 decimal places; NaN displayed as '-'.

    When clamp_negative=True, negative values are truncated to 0.00 (conventional reporting for the Among Groups column).
    Negative values are biologically meaningless (indicating "no among-group differentiation");
    truncation is the standard practice in most published papers.
    """
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return "-"
    v = float(val)
    if clamp_negative and v < 0:
        v = 0.0
    return f"{v:.2f}"


def _fmt_pvalue(val: float) -> str:
    """
    Format P values:
    - P < 0.001 is displayed as '< 0.001'
    - P < 0.05 uses 5 decimal places
    - Otherwise use 4 decimal places
    """
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return "-"
    v = float(val)
    if v < 0.001:
        return "< 0.001"
    if v < 0.05:
        return f"{v:.5f}"
    return f"{v:.4f}"


def _fmt_fstat(val: float, clamp_negative: bool = False) -> str:
    """
    Format F statistics: use 5 decimal places; display NaN as an empty string.

    When clamp_negative=True, truncate negative values to 0 for conventional FCT reporting.
    """
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return ""
    v = float(val)
    if clamp_negative and v < 0:
        v = 0.0
    return f"{v:.5f}"


def _build_row(label: str, result: dict) -> dict:
    """Convert one scenario result into a table-row dictionary."""
    two_level = result.get("two_level", True)
    n_pops = int(result.get("n_pops", 0))
    n_groups = int(result.get("n_groups", 1))

    # Percentage columns
    pct_among_groups = result.get("pct_among_groups", float("nan"))
    pct_among_pops = result.get("pct_among_pops", float("nan"))
    pct_within = result.get("pct_within", float("nan"))

    # Two-level AMOVA has no among-group variance; for three-level AMOVA,
    # negative values are truncated to 0 by reporting convention.
    if two_level or n_groups <= 1:
        col_among_groups = "-"
    else:
        col_among_groups = _fmt_pct(pct_among_groups, clamp_negative=True)

    col_among_pops = _fmt_pct(pct_among_pops)
    col_within = _fmt_pct(pct_within)
    col_pvalue = _fmt_pvalue(result.get("p_value"))

    # "Other" column: FSC, FST, and FCT for three-level AMOVA
    fst = result.get("fst", float("nan"))
    fsc = result.get("fsc", float("nan"))
    fct = result.get("fct", float("nan"))

    if two_level or n_groups <= 1:
        col_other = "-"
    else:
        parts = []
        if _fmt_fstat(fsc):
            parts.append(f"FSC: {_fmt_fstat(fsc)}")
        if _fmt_fstat(fst):
            parts.append(f"FST: {_fmt_fstat(fst)}")
        if _fmt_fstat(fct, clamp_negative=True):
            parts.append(f"FCT: {_fmt_fstat(fct, clamp_negative=True)}")
        col_other = "<br>".join(parts) if parts else "-"

    return {
        "Groupings": label,
        "Number of Populations": n_pops,
        "Number of Groups": n_groups,
        "Among Groups": col_among_groups,
        "Among Populations within Groups": col_among_pops,
        "Within Populations": col_within,
        "P-Value": col_pvalue,
        "Other": col_other,
    }


def _rows_to_markdown(rows: list[dict]) -> str:
    """Convert a list of rows into a Markdown table string."""
    if not rows:
        return ""

    headers = list(rows[0].keys())
    lines = []

    # Header row
    lines.append("| " + " | ".join(headers) + " |")
    # Separator row
    sep = [":---" if h == "Groupings" else "---:" for h in headers]
    lines.append("| " + " | ".join(sep) + " |")
    # Data rows
    for row in rows:
        cells = [str(row.get(h, "")) for h in headers]
        lines.append("| " + " | ".join(cells) + " |")

    return "\n".join(lines)


# ──────────────────────────────────────────────────────────────────────
# Core business functions
# ──────────────────────────────────────────────────────────────────────

def run(
    results_dir: str,
    scenarios_path: str,
    output_md: str,
) -> None:
    """
    Summarize all scenario results and generate a Markdown report.

    Args:
        results_dir    — Scenario result directory; each scenario subdirectory contains amova_result.tsv
        scenarios_path — Path to scenarios.yaml
        output_md      — Output Markdown report path
    """
    log.info("Reading scenario configuration: %s", scenarios_path)
    scenarios = _load_scenarios(scenarios_path)

    rows = []
    missing = []

    for scenario in scenarios:
        name = scenario["name"]
        label = scenario.get("label", name)
        result_path = Path(results_dir) / name / "amova_result.tsv"

        if not result_path.exists():
            log.warning("Scenario '%s' result file does not exist: %s", name, result_path)
            missing.append(name)
            continue

        df = pd.read_csv(result_path, sep="\t")
        if df.empty:
            log.warning("Scenario '%s' result file is empty: %s", name, result_path)
            continue

        result = df.iloc[0].to_dict()
        rows.append(_build_row(label, result))
        log.info("Loaded scenario: %s (FST=%.5f, P=%s)",
                 label, float(result.get("fst", float("nan"))),
                 _fmt_pvalue(result.get("p_value")))

    if not rows:
        raise ValueError("No valid results were found for any scenario; cannot generate report")

    if missing:
        log.warning("The following scenario results are missing and were not included in the report: %s", missing)

    # Generate Markdown content
    md_table = _rows_to_markdown(rows)
    md_content = (
        "Table 1. AMOVA results based on different groups.\n\n"
        + md_table
        + "\n"
    )

    # Write output file
    Path(output_md).parent.mkdir(parents=True, exist_ok=True)
    with open(output_md, "w", encoding="utf-8") as fh:
        fh.write(md_content)

    log.info("Generated Markdown report: %s (%d rows)", output_md, len(rows))


# ──────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Summarize all AMOVA scenario results and generate a Markdown report table"
    )
    p.add_argument("--results-dir", required=True,
                   help="Scenario result directory; each scenario subdirectory contains amova_result.tsv")
    p.add_argument("--scenarios", required=True,
                   help="Path to scenarios.yaml")
    p.add_argument("--output-md", required=True,
                   help="Output Markdown report path")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    args = build_parser().parse_args(argv)
    run(
        results_dir=args.results_dir,
        scenarios_path=args.scenarios,
        output_md=args.output_md,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
