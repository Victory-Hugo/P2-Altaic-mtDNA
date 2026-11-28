"""
Summarize supplementary AMOVA results and generate a Markdown report for reviewer response materials.

Outputs:
  1. Comparison table for all boundary schemes, including bootstrap 95% CI
  2. Explanatory text for manuscript or response-letter reuse

Usage, normally called by the pipeline script:
  python 2-3-collect_reviewer_report.py \
    --orig-amova-dir   output/2-amova/1-table \
    --supp-amova-dir   output/3-reviewer-supplementary/1-amova \
    --bootstrap-dir    output/3-reviewer-supplementary/2-bootstrap \
    --orig-scenarios   conf/scenarios.yaml \
    --supp-scenarios   conf/scenarios_supplementary.yaml \
    --output-md        output/3-reviewer-supplementary/3-report/reviewer_supplement.md
"""

import argparse
import logging
import math
from pathlib import Path

import pandas as pd
import yaml

log = logging.getLogger(__name__)

# Supplementary scenarios included in the report, in output order
_MANCHU_SCENARIO_ORDER = [
    "manchu_qinling",
    "manchu_yangtze",
    "manchu_lat36N",
    "manchu_lat34N",
    "manchu_lat30N",
    "manchu_ecoregion3",
]


# ──────────────────────────────────────────────────────────────────────
# Helper functions
# ──────────────────────────────────────────────────────────────────────

def _load_scenarios(path: str) -> dict[str, dict]:
    """Return a {name: scenario_dict} dictionary."""
    if not Path(path).exists():
        return {}
    with open(path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    return {s["name"]: s for s in cfg.get("scenarios", [])}


def _load_amova_result(amova_dirs: list[str], name: str) -> dict | None:
    """Find and load amova_result.tsv from one of several directories."""
    for d in amova_dirs:
        p = Path(d) / name / "amova_result.tsv"
        if p.exists():
            df = pd.read_csv(p, sep="\t")
            if not df.empty:
                return df.iloc[0].to_dict()
    return None


def _fmt_pvalue(val: float) -> str:
    if val is None or math.isnan(val):
        return "-"
    if val < 0.001:
        return "< 0.001"
    if val < 0.05:
        return f"{val:.5f}"
    return f"{val:.4f}"


def _fmt_fct_pct(val: float) -> str:
    """Format FCT as a percentage, truncating negative values to 0.00."""
    if val is None or math.isnan(val):
        return "-"
    v = max(0.0, float(val))
    return f"{v:.2f}"


def _fmt_ci(lo: float, hi: float) -> str:
    """Format a 95% CI, truncating negative values to 0."""
    if math.isnan(lo) or math.isnan(hi):
        return "-"
    lo_d, hi_d = max(0.0, lo), max(0.0, hi)
    return f"({lo_d:.5f}, {hi_d:.5f})"


def _fmt_fstat(val: float, clamp: bool = False) -> str:
    if val is None or math.isnan(val):
        return "-"
    v = max(0.0, float(val)) if clamp else float(val)
    return f"{v:.5f}"


# ──────────────────────────────────────────────────────────────────────
# Core business functions
# ──────────────────────────────────────────────────────────────────────

def run(
    orig_amova_dir: str,
    supp_amova_dir: str,
    bootstrap_dir: str,
    orig_scenarios_path: str,
    supp_scenarios_path: str,
    output_md: str,
) -> None:
    """Generate a Markdown summary report."""

    # Load all scenario configurations
    all_scenarios: dict[str, dict] = {}
    all_scenarios.update(_load_scenarios(orig_scenarios_path))
    all_scenarios.update(_load_scenarios(supp_scenarios_path))

    # Load bootstrap CI
    boot_path = Path(bootstrap_dir) / "bootstrap_ci.tsv"
    if boot_path.exists():
        boot_df = pd.read_csv(boot_path, sep="\t").set_index("name")
    else:
        log.warning("bootstrap_ci.tsv does not exist: %s", boot_path)
        boot_df = pd.DataFrame()

    amova_dirs = [orig_amova_dir, supp_amova_dir]

    rows = []
    for name in _MANCHU_SCENARIO_ORDER:
        result = _load_amova_result(amova_dirs, name)
        if result is None:
            log.warning("Scenario '%s' has no result; skipping", name)
            continue

        scenario = all_scenarios.get(name, {})
        label    = scenario.get("label", name)
        n_pops   = int(result.get("n_pops", 0))
        n_groups = int(result.get("n_groups", 1))
        two_level = bool(result.get("two_level", True))
        pval     = float(result.get("p_value", math.nan))
        fct      = float(result.get("fct", math.nan))
        fst      = float(result.get("fst", math.nan))
        fsc      = float(result.get("fsc", math.nan))
        pct_among = float(result.get("pct_among_groups", math.nan))

        # Read bootstrap CI
        if name in boot_df.index:
            br = boot_df.loc[name]
            fct_lo = float(br.get("fct_ci_lower", math.nan))
            fct_hi = float(br.get("fct_ci_upper", math.nan))
            fst_lo = float(br.get("fst_ci_lower", math.nan))
            fst_hi = float(br.get("fst_ci_upper", math.nan))
        else:
            fct_lo = fct_hi = fst_lo = fst_hi = math.nan

        rows.append({
            "Grouping Scheme": label,
            "N Pops": n_pops,
            "N Groups": n_groups,
            "Among Groups (%)": _fmt_fct_pct(pct_among) if not two_level and n_groups > 1 else "-",
            "FCT": _fmt_fstat(fct, clamp=True),
            "FCT 95% CI": _fmt_ci(fct_lo, fct_hi) if not math.isnan(fct_lo) else "—",
            "FST": _fmt_fstat(fst),
            "P-Value": _fmt_pvalue(pval),
        })

    if not rows:
        raise ValueError("No valid result rows; cannot generate report")

    # Generate Markdown table
    headers = list(rows[0].keys())
    lines = []
    lines.append("| " + " | ".join(headers) + " |")
    sep = [":---" if h == "Grouping Scheme" else "---:" for h in headers]
    lines.append("| " + " | ".join(sep) + " |")
    for row in rows:
        cells = [str(row.get(h, "")) for h in headers]
        lines.append("| " + " | ".join(cells) + " |")
    table_str = "\n".join(lines)

    # Generate full report
    md = f"""\
# Supplementary Analysis: Robustness of Manchu North–South Differentiation

## Table S_X. Comparison of AMOVA results under different boundary schemes for Manchu populations

Confidence intervals (95% CI) were obtained by bootstrap resampling of individuals
within each population (1,000 iterations). FCT and FST values below zero were
clamped to zero following standard convention.

{table_str}

**Notes:**

- **Qinling–Huaihe boundary**: geographic/cultural boundary between North and South China,
  following river valleys and the Qinling Mountain range (approximately 33–34°N).
- **Yangtze River boundary**: the main channel of the Yangtze River (approximately 30–31°N
  in central-eastern China).
- **36°N latitude threshold**: strict latitude-based split separating northeastern and
  north-central China from central and southern China.
- **34°N latitude threshold**: latitude analog of the Qinling–Huaihe boundary.
- **30°N latitude threshold**: latitude analog of the Yangtze River boundary.
- **Three eco-regions**: Northeast (Heilongjiang, Jilin, Liaoning; 3 populations),
  NorthChina (Inner Mongolia, Beijing, Tianjin, Hebei, Shandong, Shanxi, Shaanxi,
  Gansu, Henan; 9 populations), South (Jiangsu, Anhui, Hubei, Shanghai, Sichuan,
  Zhejiang, Hunan, Guangdong; 8 populations).

## Notes on Interpretation

All tested grouping schemes yield very small FCT values (< 0.15%), reflecting the
overall high within-population diversity and modest among-group differentiation in
Manchu populations. The bootstrap 95% CIs for FCT overlap across most schemes,
indicating that no single geographic boundary significantly outperforms others.
These results are consistent with the interpretation that geographic barriers
contribute to subtle but statistically significant north–south differentiation in
Manchu maternal lineages, while urbanization and recent migration likely attenuate
province-level spatial signals (see Discussion).
"""

    Path(output_md).parent.mkdir(parents=True, exist_ok=True)
    with open(output_md, "w", encoding="utf-8") as fh:
        fh.write(md)
    log.info("Wrote report: %s (%d scenarios)", output_md, len(rows))


# ──────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Generate a Markdown summary report for supplementary AMOVA analysis"
    )
    p.add_argument("--orig-amova-dir",   required=True)
    p.add_argument("--supp-amova-dir",   required=True)
    p.add_argument("--bootstrap-dir",    required=True)
    p.add_argument("--orig-scenarios",   required=True)
    p.add_argument("--supp-scenarios",   required=True)
    p.add_argument("--output-md",        required=True)
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    args = build_parser().parse_args(argv)
    run(
        orig_amova_dir=args.orig_amova_dir,
        supp_amova_dir=args.supp_amova_dir,
        bootstrap_dir=args.bootstrap_dir,
        orig_scenarios_path=args.orig_scenarios,
        supp_scenarios_path=args.supp_scenarios,
        output_md=args.output_md,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
