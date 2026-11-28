"""
Compute bootstrap 95% confidence intervals for AMOVA FCT and FST.

Method: resample individuals with replacement within each population while preserving
population size, recompute the allele-frequency matrix, run AMOVA point estimates
without permutation testing, and use the 2.5th/97.5th percentiles as the 95% CI.

Outputs:
  - bootstrap_ci.tsv       Observed FCT/FST values and 95% CI for each scenario
  - {scenario_name}_boot_dist.npy  Bootstrap FCT distribution arrays for plotting

Usage, normally called by the pipeline script:
  python 2-2-bootstrap_ci.py \
    --freq-matrix      output/2-amova/1-table/allele_freq_matrix.npz \
    --pop-names        output/1-parse_vcf/pop_names.txt \
    --orig-amova-dir   output/2-amova/1-table \
    --supp-amova-dir   output/3-reviewer-supplementary/1-amova \
    --group-file       input/group_master_extended.tsv \
    --orig-scenarios   conf/scenarios.yaml \
    --supp-scenarios   conf/scenarios_supplementary.yaml \
    --n-bootstrap      1000 \
    --random-seed      42 \
    --n-jobs           4 \
    --output-dir       output/3-reviewer-supplementary/2-bootstrap
"""

import argparse
import importlib.util
import logging
import math
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

log = logging.getLogger(__name__)

# Load amova_core; the filename has a numeric prefix, so importlib is required.
_core_path = Path(__file__).parent / "1-2-amova_core.py"
_spec = importlib.util.spec_from_file_location("amova_core", _core_path)
_core = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_core)

# Target scenarios for supplementary analysis
_TARGET_SCENARIO_NAMES = {
    "manchu_yangtze",
    "manchu_qinling",
    "manchu_lat34N",
    "manchu_lat30N",
    "manchu_lat36N",
    "manchu_ecoregion3",
}


# ──────────────────────────────────────────────────────────────────────
# Helper functions
# ──────────────────────────────────────────────────────────────────────

def _load_npz(path: str) -> dict:
    """Load a .npz file."""
    data = np.load(path)
    return {
        "freq_matrix": data["freq_matrix"].astype(np.float64),
        "gt_matrix":   data["gt_matrix"],
        "pop_sizes":   data["pop_sizes"],
    }


def _load_pop_names(path: str) -> list[str]:
    with open(path, encoding="utf-8") as fh:
        return [line.strip() for line in fh if line.strip()]


def _load_scenarios(path: str) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    return cfg.get("scenarios", [])


def _build_group_labels(pop_names: list[str], scenario: dict, base_dir: str) -> np.ndarray | None:
    """Build large-group labels using logic consistent with 1-3-run_amova.py."""
    group_col = scenario.get("group_col")
    if not group_col:
        return None
    group_file = str(Path(base_dir) / scenario["group_file"])
    id_col  = scenario.get("id_col", "ID")
    pop_col = scenario.get("pop_col", "Group_small")
    sep = "\t" if Path(group_file).suffix in (".tsv", ".txt") else ","
    df = pd.read_csv(group_file, sep=sep, dtype=str)
    pop_to_group = (
        df[[pop_col, group_col]]
        .dropna()
        .drop_duplicates(subset=pop_col)
        .set_index(pop_col)[group_col]
        .to_dict()
    )
    return np.array([pop_to_group.get(p, None) for p in pop_names], dtype=object)


def _apply_subset_filter(
    scenario: dict,
    pop_names: list[str],
    pop_sizes: np.ndarray,
    freq_matrix: np.ndarray,
    gt_matrix: np.ndarray,
    group_labels: np.ndarray | None,
    base_dir: str,
) -> tuple:
    """Apply subset filtering using logic consistent with 1-3-run_amova.py."""
    group_col  = scenario.get("group_col")
    subset_col = scenario.get("subset_col")
    subset_vals = scenario.get("subset_vals")

    keep_mask = np.ones(len(pop_names), dtype=bool)
    if group_labels is not None:
        for i, lbl in enumerate(group_labels):
            if lbl is None:
                keep_mask[i] = False

    if subset_col and subset_vals:
        group_file = str(Path(base_dir) / scenario["group_file"])
        pop_col    = scenario.get("pop_col", "Group_small")
        sep = "\t" if Path(group_file).suffix in (".tsv", ".txt") else ","
        df = pd.read_csv(group_file, sep=sep, dtype=str)
        pop_to_subset = (
            df[[pop_col, subset_col]]
            .dropna()
            .drop_duplicates(subset=pop_col)
            .set_index(pop_col)[subset_col]
            .to_dict()
        )
        subset_set = set(str(v) for v in subset_vals)
        for i, pname in enumerate(pop_names):
            if str(pop_to_subset.get(pname, "")) not in subset_set:
                keep_mask[i] = False

    keep_idx = np.where(keep_mask)[0]
    new_pop_names   = [pop_names[i] for i in keep_idx]
    new_pop_sizes   = pop_sizes[keep_idx]
    new_freq_matrix = freq_matrix[keep_idx, :]
    new_group_labels = group_labels[keep_idx] if group_labels is not None else None
    old_bounds = np.concatenate([[0], np.cumsum(pop_sizes)]).astype(int)
    col_idx = np.concatenate([
        np.arange(old_bounds[i], old_bounds[i + 1]) for i in keep_idx
    ])
    new_gt_matrix = gt_matrix[:, col_idx]
    return new_pop_names, new_pop_sizes, new_freq_matrix, new_gt_matrix, new_group_labels


def _bootstrap_once(
    gt_matrix: np.ndarray,
    pop_sizes: np.ndarray,
    group_labels: np.ndarray | None,
    pop_names: list[str],
    rng: np.random.Generator,
) -> tuple[float, float, float]:
    """
    Run one bootstrap iteration: resample individuals with replacement within each
    population, recompute the frequency matrix, and run an AMOVA point estimate
    with n_perm=0.

    Returns: (fct, fst, fsc); returns (nan, nan, nan) on error
    """
    n_snps = gt_matrix.shape[0]
    boundaries = np.concatenate([[0], np.cumsum(pop_sizes)]).astype(int)

    # Resample the same number of individuals with replacement within each population.
    new_cols = []
    for i, n in enumerate(pop_sizes):
        idx = rng.integers(boundaries[i], boundaries[i + 1], size=int(n))
        new_cols.append(idx)
    col_idx = np.concatenate(new_cols)
    boot_gt = gt_matrix[:, col_idx]

    # Recompute the allele-frequency matrix (dimensions: n_pops x n_snps).
    n_pops = len(pop_sizes)
    boot_freq = np.zeros((n_pops, n_snps), dtype=np.float64)
    for i, n in enumerate(pop_sizes):
        start, end = int(boundaries[i]), int(boundaries[i + 1])
        # Frequency = ALT allele count / total count (haploid: 0 or 1)
        pop_gt = boot_gt[:, start:end]
        boot_freq[i] = pop_gt.mean(axis=1)

    try:
        result = _core.run_amova(
            pop_freq=boot_freq,
            pop_sizes=pop_sizes,
            group_labels=group_labels,
            gt_matrix=boot_gt,
            pop_names=pop_names,
            n_perm=0,      # No permutation test; compute only the point estimate
            random_seed=0,
            n_jobs=1,
        )
        return (
            float(result.get("fct", math.nan)),
            float(result.get("fst", math.nan)),
            float(result.get("fsc", math.nan)),
        )
    except Exception as exc:
        log.debug("bootstrap_once failed: %s", exc)
        return (math.nan, math.nan, math.nan)


# ──────────────────────────────────────────────────────────────────────
# Core business functions
# ──────────────────────────────────────────────────────────────────────

def run(
    freq_matrix_path: str,
    pop_names_path: str,
    orig_amova_dir: str,
    supp_amova_dir: str,
    group_file: str,
    orig_scenarios_path: str,
    supp_scenarios_path: str,
    n_bootstrap: int,
    random_seed: int,
    n_jobs: int,
    output_dir: str,
    base_dir: str = ".",
) -> None:
    """
    Compute bootstrap confidence intervals for all target supplementary scenarios.

    Args:
        freq_matrix_path   — Path to allele_freq_matrix.npz
        pop_names_path     — Path to pop_names.txt
        orig_amova_dir     — AMOVA result directory for original scenarios
        supp_amova_dir     — AMOVA result directory for supplementary scenarios
        group_file         — Path to group_master_extended.tsv, used for debugging
        orig_scenarios_path — conf/scenarios.yaml
        supp_scenarios_path — conf/scenarios_supplementary.yaml
        n_bootstrap        — Number of bootstrap iterations
        random_seed        — Random seed, incremented by scenario
        n_jobs             — Number of parallel threads
        output_dir         — Output directory
        base_dir           — Project root used to resolve relative paths in scenarios
    """
    log.info("Loading frequency matrix: %s", freq_matrix_path)
    npz = _load_npz(freq_matrix_path)
    base_pop_names = _load_pop_names(pop_names_path)

    # Combine all scenarios
    all_scenarios: list[dict] = []
    for spath in [orig_scenarios_path, supp_scenarios_path]:
        if Path(spath).exists():
            all_scenarios.extend(_load_scenarios(spath))

    # Keep only target scenarios
    target_scenarios = [s for s in all_scenarios if s["name"] in _TARGET_SCENARIO_NAMES]
    log.info("Number of target scenarios: %d", len(target_scenarios))

    Path(output_dir).mkdir(parents=True, exist_ok=True)

    ci_rows = []
    for idx, scenario in enumerate(target_scenarios):
        name  = scenario["name"]
        label = scenario.get("label", name)
        seed  = random_seed + idx
        log.info("=== Scenario: %s ===", label)

        # Read observed values: search original results first, then supplementary results.
        for adir in [orig_amova_dir, supp_amova_dir]:
            rpath = Path(adir) / name / "amova_result.tsv"
            if rpath.exists():
                obs_df = pd.read_csv(rpath, sep="\t")
                break
        else:
            log.warning("Scenario '%s' result file does not exist; skipping", name)
            continue

        obs = obs_df.iloc[0].to_dict()
        obs_fct = float(obs.get("fct", math.nan))
        obs_fst = float(obs.get("fst", math.nan))
        obs_fsc = float(obs.get("fsc", math.nan))
        obs_pct = float(obs.get("pct_among_groups", math.nan))
        n_groups = int(obs.get("n_groups", 1))
        two_level = bool(obs.get("two_level", True))

        # Build the analysis subset
        group_labels = _build_group_labels(base_pop_names, scenario, base_dir)
        pop_names, pop_sizes, freq_matrix, gt_matrix, group_labels = _apply_subset_filter(
            scenario=scenario,
            pop_names=base_pop_names,
            pop_sizes=npz["pop_sizes"].copy(),
            freq_matrix=npz["freq_matrix"].copy(),
            gt_matrix=npz["gt_matrix"],
            group_labels=group_labels,
            base_dir=base_dir,
        )
        log.info("After filtering: %d populations, %d large groups", len(pop_names), n_groups)

        if two_level or n_groups <= 1:
            log.info("Two-level AMOVA: FCT is not applicable; skipping bootstrap")
            ci_rows.append({
                "name": name, "label": label,
                "n_pops": len(pop_names), "n_groups": n_groups,
                "obs_fct": obs_fct, "obs_pct_among_groups": obs_pct,
                "obs_fst": obs_fst, "obs_fsc": obs_fsc,
                "fct_ci_lower": math.nan, "fct_ci_upper": math.nan,
                "fst_ci_lower": math.nan, "fst_ci_upper": math.nan,
                "n_bootstrap": 0,
            })
            continue

        # Bootstrap
        rng = np.random.default_rng(seed)
        fcts, fsts, fscs = [], [], []

        log.info("Starting bootstrap (n=%d, jobs=%d)...", n_bootstrap, n_jobs)

        def _task(i: int) -> tuple:
            sub_rng = np.random.default_rng(seed + i + 1)
            return _bootstrap_once(gt_matrix, pop_sizes, group_labels, pop_names, sub_rng)

        with ThreadPoolExecutor(max_workers=n_jobs) as pool:
            futures = {pool.submit(_task, i): i for i in range(n_bootstrap)}
            for fut in as_completed(futures):
                fct_b, fst_b, fsc_b = fut.result()
                if not math.isnan(fct_b):
                    fcts.append(fct_b)
                    fsts.append(fst_b)
                    fscs.append(fsc_b)

        n_valid = len(fcts)
        log.info("Valid bootstrap iterations: %d / %d", n_valid, n_bootstrap)

        if n_valid < 10:
            log.warning("Too few valid iterations; CI may be unreliable")

        fct_arr = np.array(fcts)
        fst_arr = np.array(fsts)

        fct_lo = float(np.percentile(fct_arr, 2.5))  if n_valid > 0 else math.nan
        fct_hi = float(np.percentile(fct_arr, 97.5)) if n_valid > 0 else math.nan
        fst_lo = float(np.percentile(fst_arr, 2.5))  if n_valid > 0 else math.nan
        fst_hi = float(np.percentile(fst_arr, 97.5)) if n_valid > 0 else math.nan

        # Save bootstrap distribution
        np_path = Path(output_dir) / f"{name}_boot_fct.npy"
        np.save(str(np_path), fct_arr)
        log.info("Saved FCT bootstrap distribution: %s", np_path)
        log.info("FCT: obs=%.5f, 95%%CI=[%.5f, %.5f]", obs_fct, fct_lo, fct_hi)
        log.info("FST: obs=%.5f, 95%%CI=[%.5f, %.5f]", obs_fst, fst_lo, fst_hi)

        ci_rows.append({
            "name": name, "label": label,
            "n_pops": len(pop_names), "n_groups": n_groups,
            "obs_fct": obs_fct, "obs_pct_among_groups": obs_pct,
            "obs_fst": obs_fst, "obs_fsc": obs_fsc,
            "fct_ci_lower": fct_lo, "fct_ci_upper": fct_hi,
            "fst_ci_lower": fst_lo, "fst_ci_upper": fst_hi,
            "n_bootstrap": n_valid,
        })

    # Write TSV
    out_path = Path(output_dir) / "bootstrap_ci.tsv"
    pd.DataFrame(ci_rows).to_csv(str(out_path), sep="\t", index=False)
    log.info("Wrote bootstrap CI results: %s", out_path)


# ──────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Compute bootstrap 95% confidence intervals for supplementary AMOVA scenarios"
    )
    p.add_argument("--freq-matrix",      required=True)
    p.add_argument("--pop-names",        required=True)
    p.add_argument("--orig-amova-dir",   required=True)
    p.add_argument("--supp-amova-dir",   required=True)
    p.add_argument("--group-file",       required=True)
    p.add_argument("--orig-scenarios",   required=True)
    p.add_argument("--supp-scenarios",   required=True)
    p.add_argument("--n-bootstrap",      type=int, default=1000)
    p.add_argument("--random-seed",      type=int, default=42)
    p.add_argument("--n-jobs",           type=int, default=4)
    p.add_argument("--output-dir",       required=True)
    p.add_argument("--base-dir",         default=".")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    args = build_parser().parse_args(argv)
    run(
        freq_matrix_path=args.freq_matrix,
        pop_names_path=args.pop_names,
        orig_amova_dir=args.orig_amova_dir,
        supp_amova_dir=args.supp_amova_dir,
        group_file=args.group_file,
        orig_scenarios_path=args.orig_scenarios,
        supp_scenarios_path=args.supp_scenarios,
        n_bootstrap=args.n_bootstrap,
        random_seed=args.random_seed,
        n_jobs=args.n_jobs,
        output_dir=args.output_dir,
        base_dir=args.base_dir,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
