"""
Parse VCF file to generate population allele frequency matrix and genotype matrix for subsequent AMOVA computation.

Output files:
  allele_freq_matrix.npz  — Frequency matrix (populations x loci) and genotype matrix
  pop_names.txt           — Population name list (in row order)
  sample_group_map.tsv    — Filtered sample -> population mapping
  vcf_parse_summary.tsv   — Parsing statistics summary
"""

import argparse
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

log = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────────────
# Helper functions
# ──────────────────────────────────────────────────────────────────────

def _read_group_file(group_file: str, id_col: str, pop_col: str) -> pd.DataFrame:
    """Read grouping file and return a DataFrame containing only ID and population columns (deduplicated, no nulls)."""
    path = Path(group_file)
    sep = "\t" if path.suffix in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep, dtype=str)
    if id_col not in df.columns:
        raise ValueError(f"Grouping file missing column '{id_col}', actual columns: {list(df.columns)}")
    if pop_col not in df.columns:
        raise ValueError(f"Grouping file missing column '{pop_col}', actual columns: {list(df.columns)}")
    df = df[[id_col, pop_col]].dropna().drop_duplicates(subset=id_col)
    df.columns = ["sample_id", "pop_name"]
    return df


def _read_vcf_samples(vcf_path: str) -> list[str]:
    """Extract sample ID list from VCF file header."""
    with pysam.VariantFile(vcf_path, "r") as vcf:
        return list(vcf.header.samples)


def _parse_gt(vcf_path: str, contig_name: str, sample_order: list[str]) -> tuple[np.ndarray, np.ndarray]:
    """
    Read VCF record by record and extract genotype matrix.

    Returns:
        gt_matrix   — (n_snps, n_samples) int8, -1=missing, 0=REF, 1=ALT
        positions   — (n_snps,) int32, SNP positions
    """
    # Build sample name -> column index mapping
    sample_idx = {s: i for i, s in enumerate(sample_order)}
    n_samples = len(sample_order)

    gt_rows: list[np.ndarray] = []
    pos_list: list[int] = []

    with pysam.VariantFile(vcf_path, "r") as vcf:
        for rec in vcf.fetch():
            # Filter by contig
            if contig_name and rec.chrom != contig_name:
                continue
            gt_row = np.full(n_samples, -1, dtype=np.int8)
            for sname, sidx in sample_idx.items():
                try:
                    sample_gt = rec.samples[sname]["GT"]
                    allele = sample_gt[0]            # Take the first allele (haploid)
                    if allele is not None:
                        gt_row[sidx] = int(allele)
                except (KeyError, TypeError):
                    pass                             # Keep -1 (missing)
            gt_rows.append(gt_row)
            pos_list.append(rec.pos)

    if not gt_rows:
        raise ValueError(f"No variant records found in VCF for contig='{contig_name}'")

    return np.array(gt_rows, dtype=np.int8), np.array(pos_list, dtype=np.int32)


def _compute_pop_freq(
    gt_matrix: np.ndarray,       # (n_snps, N)
    pop_sizes: np.ndarray,       # (n_pops,)
) -> np.ndarray:
    """
    Compute ALT allele frequency for each population at each locus.

    Returns:
        freq_matrix — (n_pops, n_snps) float32; missing locus frequencies filled with global frequency
    """
    n_pops = len(pop_sizes)
    n_snps = gt_matrix.shape[0]
    freq = np.zeros((n_pops, n_snps), dtype=np.float32)
    boundaries = np.concatenate([[0], np.cumsum(pop_sizes)]).astype(int)

    for k in range(n_pops):
        sub = gt_matrix[:, boundaries[k]:boundaries[k + 1]]   # (n_snps, n_k)
        valid = sub >= 0
        alt = (sub == 1).sum(axis=1).astype(np.float32)
        n_valid = valid.sum(axis=1).astype(np.float32)
        mask = n_valid > 0
        freq[k, mask] = alt[mask] / n_valid[mask]

    return freq


# ──────────────────────────────────────────────────────────────────────
# Core business functions (dual-mode: can be called via import)
# ──────────────────────────────────────────────────────────────────────

def run(
    vcf_path: str,
    group_file: str,
    id_col: str,
    pop_col: str,
    contig_name: str,
    min_pop_size: int,
    output_freq_matrix: str,
    output_pop_names: str,
    output_sample_map: str,
    output_summary: str,
) -> dict:
    """
    Parse VCF and generate allele frequency matrix.

    Args:
        vcf_path          — Input VCF file path (supports .gz)
        group_file        — Sample grouping TSV file path
        id_col            — Sample ID column name in grouping file
        pop_col           — Population column name in grouping file
        contig_name       — Retain only loci from this CHROM (empty string = all)
        min_pop_size      — Minimum population sample size threshold
        output_freq_matrix — Output frequency matrix .npz file path
        output_pop_names  — Output population name .txt file path
        output_sample_map — Output sample-population mapping .tsv file path
        output_summary    — Output parsing summary .tsv file path

    Returns:
        Statistics dictionary containing n_samples_vcf, n_pops_retained, n_snps, etc.
    """
    log.info("Step 1: Reading grouping file %s", group_file)
    group_df = _read_group_file(group_file, id_col, pop_col)

    log.info("Step 2: Reading VCF sample list %s", vcf_path)
    vcf_samples = _read_vcf_samples(vcf_path)
    vcf_sample_set = set(vcf_samples)

    # Intersection matching
    matched = group_df[group_df["sample_id"].isin(vcf_sample_set)].copy()
    n_matched = len(matched)
    log.info("VCF sample count: %d, grouping file sample count: %d, matched sample count: %d",
             len(vcf_samples), len(group_df), n_matched)

    # Filter small populations
    pop_counts = matched.groupby("pop_name").size()
    retained_pops = sorted(pop_counts[pop_counts >= min_pop_size].index.tolist())
    if not retained_pops:
        raise ValueError(
            f"No populations satisfy min_pop_size={min_pop_size} after filtering; "
            f"maximum population size: {pop_counts.max() if not pop_counts.empty else 0}"
        )
    log.info("Population count (before/after filter): %d / %d (min_pop_size=%d)",
             len(pop_counts), len(retained_pops), min_pop_size)

    matched = matched[matched["pop_name"].isin(retained_pops)].copy()

    # Sort by population name to determine sample order
    matched["pop_order"] = matched["pop_name"].map(
        {p: i for i, p in enumerate(retained_pops)}
    )
    matched = matched.sort_values(["pop_order", "sample_id"]).reset_index(drop=True)

    sample_order = matched["sample_id"].tolist()
    pop_sizes = np.array(
        [int((matched["pop_name"] == p).sum()) for p in retained_pops],
        dtype=np.int32,
    )

    log.info("Step 3: Parsing VCF genotypes (contig='%s')...", contig_name)
    gt_matrix, positions = _parse_gt(vcf_path, contig_name, sample_order)
    n_snps_raw = gt_matrix.shape[0]

    # Remove loci where all samples are missing
    valid_mask = (gt_matrix >= 0).any(axis=1)
    gt_matrix = gt_matrix[valid_mask]
    positions = positions[valid_mask]
    log.info("SNP locus count (raw / after removing all-missing): %d / %d", n_snps_raw, gt_matrix.shape[0])

    log.info("Step 4: Computing allele frequency matrix...")
    freq_matrix = _compute_pop_freq(gt_matrix, pop_sizes)

    # Create output directories
    for out_path in [output_freq_matrix, output_pop_names, output_sample_map, output_summary]:
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)

    # Save frequency matrix and genotype matrix (.npz)
    np.savez_compressed(
        output_freq_matrix,
        freq_matrix=freq_matrix,
        gt_matrix=gt_matrix,
        pop_sizes=pop_sizes,
        snp_positions=positions,
    )
    log.info("Saved frequency matrix: %s", output_freq_matrix)

    # Save population names (one per line)
    with open(output_pop_names, "w", encoding="utf-8") as fh:
        fh.write("\n".join(retained_pops) + "\n")
    log.info("Saved population names: %s", output_pop_names)

    # Save sample-population mapping
    matched[["sample_id", "pop_name"]].to_csv(
        output_sample_map, sep="\t", index=False
    )
    log.info("Saved sample mapping: %s", output_sample_map)

    # Save summary
    summary_data = {
        "n_samples_vcf": len(vcf_samples),
        "n_samples_in_group_file": len(group_df),
        "n_samples_matched": n_matched,
        "n_samples_retained": int(matched.shape[0]),
        "n_pops_before_filter": len(pop_counts),
        "n_pops_retained": len(retained_pops),
        "min_pop_size_threshold": min_pop_size,
        "n_snps_raw": n_snps_raw,
        "n_snps_retained": int(gt_matrix.shape[0]),
        "contig_name": contig_name,
    }
    pd.DataFrame([summary_data]).to_csv(output_summary, sep="\t", index=False)
    log.info("Saved summary: %s", output_summary)

    log.info("Step 1 complete: %d populations x %d SNPs", len(retained_pops), gt_matrix.shape[0])
    return summary_data


# ──────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Parse VCF and generate allele frequency matrix and genotype matrix required for AMOVA"
    )
    p.add_argument("--vcf", required=True, help="Input VCF file path (supports .gz)")
    p.add_argument("--group-file", required=True, help="Sample grouping TSV file path")
    p.add_argument("--id-col", default="ID", help="Sample ID column name in grouping file (default: ID)")
    p.add_argument("--pop-col", required=True, help="Population column name in grouping file")
    p.add_argument("--contig-name", default="", help="Retain only loci from this CHROM (empty = all)")
    p.add_argument("--min-pop-size", type=int, default=20,
                   help="Minimum population sample size threshold; populations below this are excluded (default: 20)")
    p.add_argument("--output-freq-matrix", required=True,
                   help="Output frequency matrix path (.npz)")
    p.add_argument("--output-pop-names", required=True,
                   help="Output population name list path (.txt)")
    p.add_argument("--output-sample-map", required=True,
                   help="Output sample-population mapping path (.tsv)")
    p.add_argument("--output-summary", required=True,
                   help="Output parsing summary path (.tsv)")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    args = build_parser().parse_args(argv)
    run(
        vcf_path=args.vcf,
        group_file=args.group_file,
        id_col=args.id_col,
        pop_col=args.pop_col,
        contig_name=args.contig_name,
        min_pop_size=args.min_pop_size,
        output_freq_matrix=args.output_freq_matrix,
        output_pop_names=args.output_pop_names,
        output_sample_map=args.output_sample_map,
        output_summary=args.output_summary,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
