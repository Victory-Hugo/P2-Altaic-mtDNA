"""
Merge script:
1. Read direct classification results
2. Read phylogenetic candidates for the five modes and filter anchor_level < 9 or distance > 5
3. Resolve conflicts by choosing the mode with the highest Count or shortest distance.
4. Remaining entries -> Other
5. Write final results to output/ and update meta/1-summary.tsv
"""

import csv
import json
from pathlib import Path
from collections import defaultdict

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
INTER = ROOT / "intermediate"
OUTPUT = ROOT / "output"
OUTPUT.mkdir(exist_ok=True)

# ── Load PhyloTree（used to get anchor level） ───────────────────────────────────
with open(DATA / "phylotree_index_withacc_v17.2.json") as f:
    phylo = json.load(f)
haplo_nodes = phylo["haplogroups"]

def get_level(hap: str) -> int:
    if hap in haplo_nodes:
        return haplo_nodes[hap]["level"]
    # Unknown nodes receive a medium level and are not filtered.
    return 10

# ── Read direct classification ──────────────────────────────────────────────────────────────
direct: dict[str, dict] = {}
with open(INTER / "haplo_direct_classified.tsv", encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        direct[row["Haplogroup"]] = row

# ── Read count matrix for conflict-resolution count comparisons ───────────────────────────────────
count_matrix: dict[str, dict] = {}
with open(INTER / "haplo_count_matrix.tsv", encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        count_matrix[row["Haplogroup"]] = row

# ── Read candidate files for each mode ────────────────────────────────────────────────────────
# Filter parameters
MIN_ANCHOR_LEVEL = 9   # anchor phylotree level must be >= 9, excluding overly broad high-level nodes such as M/N/R.
MAX_DISTANCE = 5       # Trace distance must not exceed five levels.

# haplo → list of (mode, distance, anchor, count_in_mode)
phylo_candidates: dict[str, list] = defaultdict(list)

phylo_file = INTER / "candidates_phylo.tsv"
if not phylo_file.exists():
    print("ERROR: candidates_phylo.tsv does not exist; run 02_classify_phylo.py first.")
    raise SystemExit(1)

with open(phylo_file, encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        hap = row["Haplogroup"]
        mode = row["Mode"]
        ancestor = row.get("Ancestor", "")
        try:
            distance = int(row.get("Distance", 99))
        except ValueError:
            distance = 99
        anchor_level = get_level(ancestor)

        # Filter again as a safety check; script 02 already applied this.
        if anchor_level < MIN_ANCHOR_LEVEL or distance > MAX_DISTANCE:
            continue

        count_in_mode = int(count_matrix.get(hap, {}).get(mode, 0))
        phylo_candidates[hap].append({
            "mode": mode,
            "distance": distance,
            "ancestor": ancestor,
            "anchor_level": anchor_level,
            "count": count_in_mode,
        })

# ── Final classification decision ─────────────────────────────────────────────────────────────
results = []
stats = {"direct_A": 0, "direct_B": 0, "direct_C": 0, "phylo": 0, "other": 0}

all_haplos = list(direct.keys())
for hap in all_haplos:
    d_row = direct[hap]
    mode = d_row["Mode"]
    rule = d_row["Rule"]

    # 1. Direct classification succeeded.
    if mode not in ("Unassigned",):
        results.append({
            "Haplogroup": hap,
            "Subsistence_Mode": mode,
            "Rule": rule,
            "Ancestor": "",
            "Distance": "",
        })
        if rule == "A":
            stats["direct_A"] += 1
        elif rule == "B":
            stats["direct_B"] += 1
        else:
            stats["direct_C"] += 1
        continue

    # 2. Phylogenetic inheritance
    candidates = phylo_candidates.get(hap, [])
    if candidates:
        # Choose the best candidate by ascending distance and descending count.
        candidates.sort(key=lambda x: (x["distance"], -x["count"]))
        unique_modes = set(c["mode"] for c in candidates)
        if len(unique_modes) == 1:
            # No conflict.
            best = candidates[0]
            results.append({
                "Haplogroup": hap,
                "Subsistence_Mode": best["mode"],
                "Rule": "phylo",
                "Ancestor": best["ancestor"],
                "Distance": str(best["distance"]),
            })
            stats["phylo"] += 1
        else:
            # Conflict: choose the mode with the highest count; if tied, choose the shortest distance.
            best = max(candidates, key=lambda x: (x["count"], -x["distance"]))
            results.append({
                "Haplogroup": hap,
                "Subsistence_Mode": best["mode"],
                "Rule": "phylo_conflict",
                "Ancestor": best["ancestor"],
                "Distance": str(best["distance"]),
            })
            stats["phylo"] += 1
        continue

    # 3. Default to Other
    results.append({
        "Haplogroup": hap,
        "Subsistence_Mode": "Other",
        "Rule": "default",
        "Ancestor": "",
        "Distance": "",
    })
    stats["other"] += 1

# ── Write complete results ─────────────────────────────────────────────────────────────
fields = ["Haplogroup", "Subsistence_Mode", "Rule", "Ancestor", "Distance"]
with open(OUTPUT / "1-summary_classified.tsv", "w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(results)

print(f"Results written: {OUTPUT / '1-summary_classified.tsv'}")
print(f"\nClassification statistics:")
print(f"  Direct Rule A (exclusivity): {stats['direct_A']}")
print(f"  Direct Rule B (dominance): {stats['direct_B']}")
print(f"  Direct Rule C (first appearance): {stats['direct_C']}")
print(f"  Phylogenetic inheritance: {stats['phylo']}")
print(f"  Default to Other: {stats['other']}")
print(f"  Total: {sum(stats.values())}")

from collections import Counter
mode_dist = Counter(r["Subsistence_Mode"] for r in results)
print(f"\nFinal distribution by mode:")
for mode, cnt in sorted(mode_dist.items(), key=lambda x: -x[1]):
    print(f"  {mode}: {cnt}")

# ── Update meta/1-summary.tsv by appending the Subsistence_Mode column ────────────────────────
haplo_to_mode = {r["Haplogroup"]: r["Subsistence_Mode"] for r in results}

orig_rows = []
with open(DATA / "1-summary.tsv", encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")
    orig_fields = reader.fieldnames or ["Haplogroup"]
    for row in reader:
        orig_rows.append(row)

if "Subsistence_Mode" not in orig_fields:
    new_fields = orig_fields + ["Subsistence_Mode"]
else:
    new_fields = orig_fields

meta_path = ROOT / "meta" / "1-summary.tsv"
with open(meta_path, "w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=new_fields, delimiter="\t")
    writer.writeheader()
    for row in orig_rows:
        hap = row["Haplogroup"].strip()
        row["Subsistence_Mode"] = haplo_to_mode.get(hap, "Other")
        writer.writerow(row)

print(f"\nmeta/1-summary.tsv updated with appended Subsistence_Mode column")
