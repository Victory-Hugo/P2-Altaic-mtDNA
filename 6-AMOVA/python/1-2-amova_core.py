"""
AMOVA (Analysis of Molecular Variance) core algorithm library.

Implements the allele frequency method of Excoffier et al. (1992) Genetics 131:479-491,
applicable to biallelic haploid SNP data (mitochondrial DNA).

For import use only; no CLI entry point.

Algorithm overview:
  SSD computation uses the allele frequency method (avoids constructing an N×N distance matrix):
    SSD_total       = Σ_l [ N * p_l * (1 - p_l) ]
    SSD_within      = Σ_l Σ_k [ n_k * p_kl * (1 - p_kl) ]
    SSD_among_pops  = SSD_within_group - SSD_within
    SSD_among_groups = SSD_total - SSD_within_group
"""

import logging
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any

import numpy as np

log = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────────────
# SSD computation
# ──────────────────────────────────────────────────────────────────────

def compute_ssd(
    pop_freq: np.ndarray,              # (n_pops, n_snps) float64/float32
    pop_sizes: np.ndarray,             # (n_pops,) int
    group_labels: np.ndarray | None,   # (n_pops,) integer or string; None = 2-level AMOVA
) -> dict[str, float]:
    """
    Compute the sum of squared deviations (SSD) for each AMOVA level.

    For biallelic haploid data:
      SSD_within = Σ_l Σ_k [ n_k * p_kl * (1 - p_kl) ]

    Args:
        pop_freq     — ALT allele frequency for each population at each locus, (n_pops, n_snps)
        pop_sizes    — Sample sizes for each population
        group_labels — Large-group label for each population; None means 2-level AMOVA

    Returns:
        Dictionary containing ssd_total, ssd_within, ssd_among_pops, ssd_among_groups
    """
    pop_freq = np.asarray(pop_freq, dtype=np.float64)
    pop_sizes = np.asarray(pop_sizes, dtype=np.float64)
    n_total = float(pop_sizes.sum())

    # Global allele frequency (weighted average)
    p_global = (pop_freq * pop_sizes[:, None]).sum(axis=0) / n_total  # (n_snps,)

    # SSD_total = Σ_l [ N * p_l * (1 - p_l) ]
    ssd_total = float((n_total * p_global * (1.0 - p_global)).sum())

    # SSD_within = Σ_l Σ_k [ n_k * p_kl * (1 - p_kl) ]
    ssd_within = float((pop_sizes[:, None] * pop_freq * (1.0 - pop_freq)).sum())

    # 2-level: all populations treated as one large group
    if group_labels is None:
        ssd_within_group = ssd_total   # Same as total (no large-group layer)
        ssd_among_groups = 0.0
        ssd_among_pops = ssd_total - ssd_within
        return {
            "ssd_total": ssd_total,
            "ssd_within": ssd_within,
            "ssd_among_pops": ssd_among_pops,
            "ssd_among_groups": ssd_among_groups,
            "ssd_within_group": ssd_within_group,
        }

    # 3-level: compute within-group allele frequencies and SSD_within_group
    group_arr = np.asarray(group_labels)
    unique_groups = np.unique(group_arr)
    ssd_within_group = 0.0
    for g in unique_groups:
        mask = group_arr == g
        n_g = float(pop_sizes[mask].sum())
        if n_g == 0:
            continue
        # Within-group weighted average frequency
        p_gl = (pop_freq[mask] * pop_sizes[mask, None]).sum(axis=0) / n_g
        ssd_within_group += float((n_g * p_gl * (1.0 - p_gl)).sum())

    ssd_among_pops = ssd_within_group - ssd_within
    ssd_among_groups = ssd_total - ssd_within_group

    return {
        "ssd_total": ssd_total,
        "ssd_within": ssd_within,
        "ssd_among_pops": ssd_among_pops,
        "ssd_among_groups": ssd_among_groups,
        "ssd_within_group": ssd_within_group,
    }


# ──────────────────────────────────────────────────────────────────────
# Variance component coefficients (Excoffier 1992 Appendix)
# ──────────────────────────────────────────────────────────────────────

def compute_nc_coefficients(
    pop_sizes: np.ndarray,             # (n_pops,)
    group_labels: np.ndarray | None,   # (n_pops,) or None
) -> tuple[float, float]:
    """
    Compute AMOVA variance component coefficients n̄_c and ñ_c (Excoffier 1992).

    n̄_c: coefficient in E[MSP] = Vc + n̄_c * Vb
    ñ_c: coefficient in E[MSG] = Vc + n̄_c * Vb + ñ_c * Va

    2-level AMOVA (group_labels=None) uses only n̄_c; ñ_c returns np.nan.
    """
    pop_sizes = np.asarray(pop_sizes, dtype=np.float64)
    n_total = float(pop_sizes.sum())
    r = len(pop_sizes)      # number of populations

    if group_labels is None:
        # 2-level: n̄_c = [N - Σ_k n²_k / N] / (r - 1)
        if r <= 1:
            return np.nan, np.nan
        nc_bar = (n_total - float((pop_sizes ** 2).sum()) / n_total) / (r - 1)
        return float(nc_bar), np.nan

    # 3-level
    group_arr = np.asarray(group_labels)
    unique_groups = np.unique(group_arr)
    s = len(unique_groups)  # number of large groups

    # Σ_γ (1/n_γ) * Σ_{α∈γ} n²_α
    inner_sum = 0.0
    for g in unique_groups:
        mask = group_arr == g
        n_g = float(pop_sizes[mask].sum())
        if n_g == 0:
            continue
        inner_sum += float((pop_sizes[mask] ** 2).sum()) / n_g

    # n̄_c = [N - inner_sum] / (r - s)
    df_p = r - s
    if df_p <= 0:
        nc_bar = np.nan
    else:
        nc_bar = (n_total - inner_sum) / df_p

    # ñ_c = (N - Σ_γ n²_γ / N) / (s - 1)
    # This coefficient corresponds to σ²_a in E[MSG], equivalent to the effective inter-group sample size
    # Analogous to the n̄_c formula (same adjustment applied at the group level)
    n_g_vals = np.array([
        float(pop_sizes[group_arr == g].sum()) for g in unique_groups
    ])
    ng_sq_sum = float((n_g_vals ** 2).sum()) / n_total   # Σ_γ n²_γ / N

    df_g = s - 1
    if df_g <= 0:
        nc_tilde = np.nan
    else:
        nc_tilde = (n_total - ng_sq_sum) / df_g

    return float(nc_bar), float(nc_tilde)


# ──────────────────────────────────────────────────────────────────────
# Degrees of freedom
# ──────────────────────────────────────────────────────────────────────

def compute_degrees_of_freedom(
    pop_sizes: np.ndarray,
    group_labels: np.ndarray | None,
) -> dict[str, int]:
    """
    Compute degrees of freedom for each AMOVA level.

    Returns:
        df_among_groups, df_among_pops, df_within (df_among_groups=0 for 2-level AMOVA)
    """
    pop_sizes = np.asarray(pop_sizes, dtype=np.int64)
    n_total = int(pop_sizes.sum())
    r = len(pop_sizes)

    if group_labels is None:
        return {
            "df_among_groups": 0,
            "df_among_pops": r - 1,
            "df_within": n_total - r,
        }

    group_arr = np.asarray(group_labels)
    s = len(np.unique(group_arr))
    return {
        "df_among_groups": s - 1,
        "df_among_pops": r - s,
        "df_within": n_total - r,
    }


# ──────────────────────────────────────────────────────────────────────
# Variance component solving
# ──────────────────────────────────────────────────────────────────────

def solve_variance_components(
    ssd: dict[str, float],
    df: dict[str, int],
    nc_bar: float,
    nc_tilde: float,
    two_level: bool,
) -> tuple[float, float, float]:
    """
    Back-solve variance components Va, Vb, Vc from mean squares (MS).

    Expected mean squares:
      E[MSW] = Vc
      E[MSP] = Vc + n̄_c * Vb
      E[MSG] = Vc + n̄_c * Vb + ñ_c * Va

    Args:
        ssd       — Return value from compute_ssd()
        df        — Return value from compute_degrees_of_freedom()
        nc_bar    — Coefficient n̄_c
        nc_tilde  — Coefficient ñ_c (ignored in 2-level AMOVA)
        two_level — True = 2-level AMOVA (no super-grouping)

    Returns:
        (Va, Vb, Vc) — 3 variance components (Va = among groups, Vb = among populations within groups, Vc = within populations)
    """
    df_g = df["df_among_groups"]
    df_p = df["df_among_pops"]
    df_w = df["df_within"]

    # Mean squares
    ms_w = ssd["ssd_within"] / df_w if df_w > 0 else 0.0
    ms_p = ssd["ssd_among_pops"] / df_p if df_p > 0 else 0.0

    vc = ms_w  # E[MSW] = Vc

    # Vb = (MSP - Vc) / n̄_c
    if np.isnan(nc_bar) or nc_bar == 0:
        vb = 0.0
    else:
        vb = (ms_p - vc) / nc_bar

    if two_level:
        return 0.0, vb, vc

    # Va = (MSG - MSP) / ñ_c
    ms_g = ssd["ssd_among_groups"] / df_g if df_g > 0 else 0.0
    if np.isnan(nc_tilde) or nc_tilde == 0:
        va = 0.0
    else:
        va = (ms_g - ms_p) / nc_tilde

    return va, vb, vc


# ──────────────────────────────────────────────────────────────────────
# F-statistics
# ──────────────────────────────────────────────────────────────────────

def compute_f_statistics(
    va: float,
    vb: float,
    vc: float,
    two_level: bool,
) -> dict[str, float]:
    """
    Compute F-statistics (FST, FSC, FCT) from variance components.

    FST = (Va + Vb) / (Va + Vb + Vc)   — Overall population differentiation
    FSC = Vb / (Vb + Vc)                — Among-population differentiation within groups
    FCT = Va / (Va + Vb + Vc)           — Among-group differentiation

    2-level AMOVA: FST = Vb / (Vb + Vc); FSC/FCT are both NaN.
    """
    v_total = va + vb + vc
    if v_total == 0:
        return {"fst": np.nan, "fsc": np.nan, "fct": np.nan}

    fst = (va + vb) / v_total
    if two_level:
        return {"fst": float(fst), "fsc": np.nan, "fct": np.nan}

    fsc = vb / (vb + vc) if (vb + vc) != 0 else np.nan
    fct = va / v_total

    return {"fst": float(fst), "fsc": float(fsc), "fct": float(fct)}


# ──────────────────────────────────────────────────────────────────────
# Permutation test
# ──────────────────────────────────────────────────────────────────────

def _perm_chunk_worker(
    gt_T: np.ndarray,          # (N, n_snps) C-order, read-only shared
    n_chunk: int,              # Number of permutations in this batch
    boundaries: np.ndarray,   # Population boundaries
    pop_sizes: np.ndarray,    # (n_pops,) int64
    pop_sizes_f: np.ndarray,  # (n_pops,) float64
    ssd_total: float,
    df_within: int,
    df_among_pops: int,
    nc_bar: float,
    obs_fst: float,
    seed: int,                 # Independent random seed for this batch
) -> int:
    """Single-batch permutation worker function, called in parallel by ThreadPoolExecutor."""
    rng = np.random.default_rng(seed)
    n_total = int(pop_sizes.sum())
    n_pops = len(pop_sizes)
    n_snps = gt_T.shape[1]
    alt_by_pop = np.empty((n_pops, n_snps), dtype=np.int32)
    nv_by_pop  = np.empty((n_pops, n_snps), dtype=np.int32)
    count_ge = 0
    for _ in range(n_chunk):
        perm_idx = rng.permutation(n_total)
        for k in range(n_pops):
            b0, b1 = int(boundaries[k]), int(boundaries[k + 1])
            sub = gt_T[perm_idx[b0:b1], :]
            alt_by_pop[k] = (sub == 1).sum(axis=0, dtype=np.int32)
            nv_by_pop[k]  = (sub >= 0).sum(axis=0, dtype=np.int32)
        safe_nv = np.where(nv_by_pop > 0, nv_by_pop.astype(np.float64), 1.0)
        p_kl = alt_by_pop.astype(np.float64) / safe_nv
        ssd_w = float((pop_sizes_f[:, None] * p_kl * (1.0 - p_kl) * (nv_by_pop > 0)).sum())
        ssd_p = ssd_total - ssd_w
        ms_w = ssd_w / df_within if df_within > 0 else 0.0
        ms_p = ssd_p / df_among_pops if df_among_pops > 0 else 0.0
        vc = ms_w
        vb = (ms_p - vc) / nc_bar if not (np.isnan(nc_bar) or nc_bar == 0) else 0.0
        denom = vb + vc
        fst = vb / denom if denom > 0 else 0.0
        if fst >= obs_fst:
            count_ge += 1
    return count_ge


def permutation_test(
    gt_matrix: np.ndarray,             # (n_snps, N) int8, samples ordered by population
    pop_sizes: np.ndarray,             # (n_pops,)
    group_labels: np.ndarray | None,
    obs_fst: float,
    n_perm: int,
    rng: np.random.Generator,
    two_level: bool,
    ssd_total: float,                  # Pre-computed constant to avoid redundant computation
    df_within: int,
    df_among_pops: int,
    nc_bar: float,
    n_jobs: int = 1,                   # Number of parallel threads (1 = serial)
) -> float:
    """
    Individual-level permutation test: shuffle individual-to-population assignment while keeping population sizes fixed, recompute FST.

    P-value = (count_perm_FST >= obs_FST + 1) / (n_perm + 1)

    When n_jobs > 1, n_perm is evenly divided among multiple threads (ThreadPoolExecutor).
    NumPy C-layer operations release the GIL, enabling true parallelism in multi-threaded mode.
    """
    pop_sizes = np.asarray(pop_sizes, dtype=np.int64)
    n_pops = len(pop_sizes)
    n_total = int(pop_sizes.sum())
    pop_sizes_f = pop_sizes.astype(np.float64)
    boundaries = np.concatenate([[0], np.cumsum(pop_sizes)]).astype(int)
    gt_T = np.ascontiguousarray(gt_matrix.T)   # (N, n_snps) C-order, row indexing cache-friendly

    # Generate independent seeds for each batch (in main thread, ensures reproducibility)
    n_workers = max(1, n_jobs)
    chunk_sizes = [n_perm // n_workers] * n_workers
    for i in range(n_perm % n_workers):
        chunk_sizes[i] += 1
    seeds = rng.integers(0, 2**31, size=n_workers)

    kwargs = dict(
        gt_T=gt_T,
        boundaries=boundaries,
        pop_sizes=pop_sizes,
        pop_sizes_f=pop_sizes_f,
        ssd_total=ssd_total,
        df_within=df_within,
        df_among_pops=df_among_pops,
        nc_bar=nc_bar,
        obs_fst=obs_fst,
    )

    if n_workers == 1:
        count_ge = _perm_chunk_worker(n_chunk=chunk_sizes[0], seed=int(seeds[0]), **kwargs)
    else:
        count_ge = 0
        with ThreadPoolExecutor(max_workers=n_workers) as pool:
            futures = [
                pool.submit(_perm_chunk_worker,
                            n_chunk=chunk_sizes[i], seed=int(seeds[i]), **kwargs)
                for i in range(n_workers)
            ]
            for f in as_completed(futures):
                count_ge += f.result()

    p_value = (count_ge + 1) / (n_perm + 1)
    return float(p_value)


# ──────────────────────────────────────────────────────────────────────
# Top-level entry point: complete AMOVA workflow
# ──────────────────────────────────────────────────────────────────────

def run_amova(
    pop_freq: np.ndarray,              # (n_pops, n_snps)
    pop_sizes: np.ndarray,             # (n_pops,)
    group_labels: np.ndarray | None,   # (n_pops,) or None
    gt_matrix: np.ndarray,             # (n_snps, N) int8
    pop_names: list[str],              # Population names (for logging)
    n_perm: int,
    random_seed: int,
    n_jobs: int = 1,                   # Parallel threads for permutation test
) -> dict[str, Any]:
    """
    Execute the complete AMOVA workflow: SSD computation -> variance components -> F-statistics -> permutation test.

    Args:
        pop_freq    — (n_pops, n_snps) allele frequency matrix
        pop_sizes   — (n_pops,) sample sizes for each population
        group_labels — (n_pops,) large-group labels; None = 2-level AMOVA
        gt_matrix   — (n_snps, N) genotype matrix (-1 = missing)
        pop_names   — population name list
        n_perm      — number of permutations
        random_seed — random seed

    Returns:
        Dictionary containing all statistics
    """
    two_level = group_labels is None
    pop_sizes = np.asarray(pop_sizes, dtype=np.int64)
    n_pops = len(pop_sizes)
    n_total = int(pop_sizes.sum())

    if group_labels is not None:
        group_arr = np.asarray(group_labels)
        n_groups = len(np.unique(group_arr))
    else:
        n_groups = 1

    log.info("Running AMOVA: %d populations, %d groups, %d samples, %s-level structure",
             n_pops, n_groups, n_total, "2" if two_level else "3")

    # 1. SSD computation
    ssd = compute_ssd(pop_freq, pop_sizes, group_labels)
    log.info("SSD — total=%.4f  within=%.4f  among_pops=%.4f  among_groups=%.4f",
             ssd["ssd_total"], ssd["ssd_within"],
             ssd["ssd_among_pops"], ssd["ssd_among_groups"])

    # 2. Degrees of freedom
    df = compute_degrees_of_freedom(pop_sizes, group_labels)
    log.info("Degrees of freedom — groups=%d  pops=%d  within=%d",
             df["df_among_groups"], df["df_among_pops"], df["df_within"])

    # 3. Variance component coefficients
    nc_bar, nc_tilde = compute_nc_coefficients(pop_sizes, group_labels)
    log.info("Coefficients — n̄_c=%.4f  ñ_c=%s",
             nc_bar if not np.isnan(nc_bar) else float("nan"),
             f"{nc_tilde:.4f}" if not np.isnan(nc_tilde) else "N/A")

    # 4. Variance components
    va, vb, vc = solve_variance_components(ssd, df, nc_bar, nc_tilde, two_level)
    v_total = va + vb + vc
    log.info("Variance components — Va=%.6f  Vb=%.6f  Vc=%.6f  Total=%.6f",
             va, vb, vc, v_total)

    # 5. F-statistics
    f_stats = compute_f_statistics(va, vb, vc, two_level)
    log.info("F-statistics — FST=%.5f  FSC=%s  FCT=%s",
             f_stats["fst"],
             f"{f_stats['fsc']:.5f}" if not np.isnan(f_stats["fsc"]) else "N/A",
             f"{f_stats['fct']:.5f}" if not np.isnan(f_stats["fct"]) else "N/A")

    # 6. Percentage variance components
    if v_total != 0:
        pct_among_groups = 100.0 * va / v_total
        pct_among_pops = 100.0 * vb / v_total
        pct_within = 100.0 * vc / v_total
    else:
        pct_among_groups = pct_among_pops = pct_within = np.nan

    # 7. Permutation test (based on FST)
    log.info("Starting permutation test (n=%d, threads=%d)...", n_perm, n_jobs)
    rng = np.random.default_rng(random_seed)
    p_value = permutation_test(
        gt_matrix=gt_matrix,
        pop_sizes=pop_sizes,
        group_labels=group_labels,
        obs_fst=f_stats["fst"],
        n_perm=n_perm,
        rng=rng,
        two_level=two_level,
        ssd_total=ssd["ssd_total"],
        df_within=df["df_within"],
        df_among_pops=df["df_among_pops"],
        nc_bar=nc_bar,
        n_jobs=n_jobs,
    )
    log.info("Permutation test P-value = %.5f", p_value)

    return {
        # Basic information
        "n_pops": n_pops,
        "n_groups": n_groups,
        "n_total": n_total,
        "two_level": two_level,
        # SSD
        "ssd_total": ssd["ssd_total"],
        "ssd_within": ssd["ssd_within"],
        "ssd_among_pops": ssd["ssd_among_pops"],
        "ssd_among_groups": ssd["ssd_among_groups"],
        # Degrees of freedom
        "df_among_groups": df["df_among_groups"],
        "df_among_pops": df["df_among_pops"],
        "df_within": df["df_within"],
        # Variance components
        "va": va,
        "vb": vb,
        "vc": vc,
        # Percentages
        "pct_among_groups": pct_among_groups,
        "pct_among_pops": pct_among_pops,
        "pct_within": pct_within,
        # F-statistics
        "fst": f_stats["fst"],
        "fsc": f_stats["fsc"],
        "fct": f_stats["fct"],
        # Permutation test
        "p_value": p_value,
        "n_perm": n_perm,
    }
