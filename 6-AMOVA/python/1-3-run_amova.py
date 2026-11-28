"""
Read the frequency matrix output from Step 1, iterate over analysis scenarios in scenarios.yaml,
run AMOVA independently for each scenario, and write results to TSV files.
"""

import argparse
import hashlib
import json
import logging
from pathlib import Path

import importlib.util

import numpy as np
import pandas as pd
import yaml

# Project algorithm library: filename contains numeric prefix, requires importlib to load
_core_path = Path(__file__).parent / "1-2-amova_core.py"
_spec = importlib.util.spec_from_file_location("amova_core", _core_path)
_core = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_core)

log = logging.getLogger(__name__)

_AMOVA_CORE = _core   # Allows tests to inject a mock


# ──────────────────────────────────────────────────────────────────────
# Helper functions
# ──────────────────────────────────────────────────────────────────────

def _load_npz(freq_matrix_path: str) -> dict[str, np.ndarray]:
    """Load the .npz file produced by Step 1 and return a dictionary of arrays."""
    data = np.load(freq_matrix_path)
    return {
        "freq_matrix": data["freq_matrix"].astype(np.float64),
        "gt_matrix": data["gt_matrix"],
        "pop_sizes": data["pop_sizes"],
        "snp_positions": data["snp_positions"],
    }


def _load_pop_names(pop_names_path: str) -> list[str]:
    """Load the population name file produced by Step 1."""
    with open(pop_names_path, encoding="utf-8") as fh:
        names = [line.strip() for line in fh if line.strip()]
    return names


def _load_scenarios(scenarios_path: str) -> list[dict]:
    """Parse scenarios.yaml and return the list of scenarios."""
    with open(scenarios_path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    scenarios = cfg.get("scenarios", [])
    if not scenarios:
        raise ValueError(f"No scenarios found in scenarios.yaml: {scenarios_path}")
    return scenarios


def _compute_scenario_key(
    step1_key: str,
    scenario: dict,
    permutation_n: int,
    scene_seed: int,
) -> str:
    """
    Compute the cache fingerprint for a single scenario.

    Components: Step1 fingerprint + scenario definition (including grouping file path, column names, subset, etc.)
                + number of permutations + random seed for this scenario.
    Any change in any component invalidates the cache and triggers recomputation.
    """
    src = json.dumps(
        {
            "step1_key": step1_key,
            "scenario": scenario,
            "permutation_n": permutation_n,
            "scene_seed": scene_seed,
        },
        sort_keys=True,
        ensure_ascii=False,
    )
    return hashlib.md5(src.encode()).hexdigest()


_SCENARIO_CACHE_FILENAME = ".amova_cache"


def _build_group_labels(
    pop_names: list[str],
    scenario: dict,
    base_dir: str,
) -> np.ndarray | None:
    """
    Build a large-group label array aligned with pop_names order, based on scenario configuration.

    Returns None if group_col is None (2-level AMOVA).
    Populations not found in the scenario's grouping file will be marked as None and filtered out later.
    """
    group_col = scenario.get("group_col")
    if not group_col:
        return None

    group_file = str(Path(base_dir) / scenario["group_file"])
    id_col = scenario.get("id_col", "ID")
    pop_col = scenario.get("pop_col", "Group_small")
    sep = "\t" if Path(group_file).suffix in (".tsv", ".txt") else ","

    df = pd.read_csv(group_file, sep=sep, dtype=str)
    if pop_col not in df.columns or group_col not in df.columns:
        raise ValueError(
            f"Grouping file {group_file} missing column: {pop_col} or {group_col}"
        )

    # Each population only needs its corresponding large-group label (one row suffices)
    pop_to_group = (
        df[[pop_col, group_col]]
        .dropna()
        .drop_duplicates(subset=pop_col)
        .set_index(pop_col)[group_col]
        .to_dict()
    )

    labels = []
    for pname in pop_names:
        labels.append(pop_to_group.get(pname, None))

    return np.array(labels, dtype=object)


def _apply_subset_filter(
    scenario: dict,
    pop_names: list[str],
    pop_sizes: np.ndarray,
    freq_matrix: np.ndarray,
    gt_matrix: np.ndarray,
    group_labels: np.ndarray | None,
    base_dir: str,
) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]:
    """
    Filter populations according to the scenario's subset_filter configuration.

    subset_col / subset_vals specify which populations to retain (e.g., retain only Manchu).
    Also removes populations whose group_labels are None (no large-group mapping).
    """
    group_col = scenario.get("group_col")
    subset_col = scenario.get("subset_col")
    subset_vals = scenario.get("subset_vals")

    # Build filter mask (default: retain all)
    keep_mask = np.ones(len(pop_names), dtype=bool)

    # Remove populations with no large-group mapping
    if group_labels is not None:
        for i, lbl in enumerate(group_labels):
            if lbl is None:
                keep_mask[i] = False

    # Subset filtering (independent of group_labels: can still filter by subset_col when group_col=null)
    if subset_col and subset_vals:
        group_file = str(Path(base_dir) / scenario["group_file"])
        pop_col = scenario.get("pop_col", "Group_small")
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

    # Apply mask
    keep_idx = np.where(keep_mask)[0]
    if len(keep_idx) == 0:
        raise ValueError("No populations remain after filtering; please check the subset_filter configuration")

    # Filter pop_names, pop_sizes, freq_matrix
    new_pop_names = [pop_names[i] for i in keep_idx]
    new_pop_sizes = pop_sizes[keep_idx]
    new_freq_matrix = freq_matrix[keep_idx, :]
    new_group_labels = group_labels[keep_idx] if group_labels is not None else None

    # Filter gt_matrix (columns are ordered by population; sample boundaries must be rebuilt from pop_sizes)
    old_boundaries = np.concatenate([[0], np.cumsum(pop_sizes)]).astype(int)
    col_indices = np.concatenate([
        np.arange(old_boundaries[i], old_boundaries[i + 1])
        for i in keep_idx
    ])
    new_gt_matrix = gt_matrix[:, col_indices]

    return new_pop_names, new_pop_sizes, new_freq_matrix, new_gt_matrix, new_group_labels


# ──────────────────────────────────────────────────────────────────────
# Core business functions
# ──────────────────────────────────────────────────────────────────────

def run(
    freq_matrix_path: str,
    pop_names_path: str,
    scenarios_path: str,
    base_dir: str,
    output_dir: str,
    permutation_n: int,
    random_seed: int,
    overwrite: bool = True,
    n_jobs: int = 1,
    step1_key: str = "",
) -> dict:
    """
    Iterate over all scenarios, run AMOVA for each, and save results.

    Checkpoint-resume: each scenario independently maintains a cache key (.amova_cache),
    determined jointly by step1_key + scenario definition + permutation parameters.
    If overwrite=False and the cache hits, the scenario is skipped; if overwrite=True, recompute and refresh the cache.

    Args:
        freq_matrix_path — .npz file produced by Step 1
        pop_names_path   — population name .txt file produced by Step 1
        scenarios_path   — scenarios.yaml path
        base_dir         — project root directory (used to resolve relative paths in scenarios)
        output_dir       — root output directory for scenario results
        permutation_n    — number of permutation tests
        random_seed      — random seed (incremented per scenario to ensure independence)
        overwrite        — whether to overwrite existing results
        n_jobs           — parallel threads for permutation test
        step1_key        — Step 1 input fingerprint (passed in by pipeline.sh)

    Returns:
        {"n_scenarios": int, "results": [per-scenario-dict]}
    """
    log.info("Loading frequency matrix: %s", freq_matrix_path)
    npz = _load_npz(freq_matrix_path)
    base_pop_names = _load_pop_names(pop_names_path)

    if len(base_pop_names) != npz["freq_matrix"].shape[0]:
        raise ValueError(
            f"Population count mismatch: pop_names.txt has {len(base_pop_names)} rows, "
            f"freq_matrix has {npz['freq_matrix'].shape[0]} columns"
        )

    log.info("Loading analysis scenarios: %s", scenarios_path)
    scenarios = _load_scenarios(scenarios_path)
    log.info("Total %d scenarios", len(scenarios))

    out_root = Path(output_dir)
    results_summary = []

    for idx, scenario in enumerate(scenarios):
        name = scenario["name"]
        label = scenario.get("label", name)
        scene_seed = random_seed + idx
        log.info("═══ Scenario %d/%d: %s ═══", idx + 1, len(scenarios), label)

        out_dir = out_root / name
        result_path = out_dir / "amova_result.tsv"
        cache_file = out_dir / _SCENARIO_CACHE_FILENAME

        # ── Cache hit check ──────────────────────────────────────────────────────
        scenario_key = _compute_scenario_key(step1_key, scenario, permutation_n, scene_seed)

        if (
            not overwrite
            and result_path.exists()
            and cache_file.exists()
            and cache_file.read_text().strip() == scenario_key
        ):
            log.info("Cache hit, skipping scenario: %s", name)
            results_summary.append({"name": name, "status": "cache_hit"})
            continue

        if not overwrite and result_path.exists() and not (
            cache_file.exists() and cache_file.read_text().strip() == scenario_key
        ):
            log.info("Cache invalidated (scenario definition or parameters changed), recomputing: %s", name)

        out_dir.mkdir(parents=True, exist_ok=True)

        # 1. Build large-group labels
        group_labels = _build_group_labels(base_pop_names, scenario, base_dir)

        # 2. Subset filtering
        pop_names, pop_sizes, freq_matrix, gt_matrix, group_labels = _apply_subset_filter(
            scenario=scenario,
            pop_names=base_pop_names,
            pop_sizes=npz["pop_sizes"].copy(),
            freq_matrix=npz["freq_matrix"].copy(),
            gt_matrix=npz["gt_matrix"],
            group_labels=group_labels,
            base_dir=base_dir,
        )
        log.info("Populations after filtering: %d, samples: %d", len(pop_names), int(pop_sizes.sum()))

        # 3. Run AMOVA
        result = _AMOVA_CORE.run_amova(
            pop_freq=freq_matrix,
            pop_sizes=pop_sizes,
            group_labels=group_labels,
            gt_matrix=gt_matrix,
            pop_names=pop_names,
            n_perm=permutation_n,
            random_seed=scene_seed,
            n_jobs=n_jobs,
        )
        result["name"] = name
        result["label"] = label

        # 4. Save results TSV and update cache key
        df_result = pd.DataFrame([result])
        df_result.to_csv(result_path, sep="\t", index=False)
        cache_file.write_text(scenario_key)
        log.info("Saved results: %s", result_path)

        results_summary.append({"name": name, "status": "completed", "fst": result["fst"]})

    log.info("All scenarios processed")
    return {"n_scenarios": len(scenarios), "results": results_summary}


# ──────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Iterate over scenario configurations, run AMOVA for each scenario, and save results"
    )
    p.add_argument("--freq-matrix", required=True,
                   help="Path to the .npz frequency matrix file produced by Step 1")
    p.add_argument("--pop-names", required=True,
                   help="Path to the population name .txt file produced by Step 1")
    p.add_argument("--scenarios", required=True,
                   help="Path to scenarios.yaml file")
    p.add_argument("--base-dir", required=True,
                   help="Project root directory (used to resolve relative paths in scenarios)")
    p.add_argument("--output-dir", required=True,
                   help="Output directory for scenario results (one subdirectory per scenario)")
    p.add_argument("--permutation-n", type=int, default=1000,
                   help="Number of permutation tests (default: 1000)")
    p.add_argument("--random-seed", type=int, default=42,
                   help="Random seed (default: 42)")
    p.add_argument("--overwrite", type=int, default=1,
                   help="Whether to overwrite existing results (1=yes, 0=no, default: 1)")
    p.add_argument("--n-jobs", type=int, default=1,
                   help="Parallel threads for permutation test (default: 1, recommend setting to number of CPU cores)")
    p.add_argument("--step1-key", default="",
                   help="Step 1 input fingerprint (passed in by pipeline.sh, used for scenario caching)")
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
        scenarios_path=args.scenarios,
        base_dir=args.base_dir,
        output_dir=args.output_dir,
        permutation_n=args.permutation_n,
        random_seed=args.random_seed,
        overwrite=bool(args.overwrite),
        n_jobs=args.n_jobs,
        step1_key=args.step1_key,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
