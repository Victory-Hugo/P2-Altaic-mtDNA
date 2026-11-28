"""
Phylogenetic-inheritance classification: for all unassigned haplogroups,
trace parent nodes upward step by step (up to MAX_DIST levels),
and inherit the subsistence mode from the nearest assigned ancestor.
Filter condition: anchor level >= MIN_ANCHOR_LEVEL.
All modes are processed in one pass; results are written to intermediate/candidates_phylo.tsv.
"""

import csv
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
INTER = ROOT / "intermediate"

MAX_DIST = 5
MIN_ANCHOR_LEVEL = 9

# ── Load PhyloTree ─────────────────────────────────────────────────────────────
with open(DATA / "phylotree_index_withacc_v17.2.json") as f:
    phylo = json.load(f)
haplo_nodes: dict = phylo["haplogroups"]

def get_parent(hap: str) -> str | None:
    node = haplo_nodes.get(hap)
    if node:
        p = node.get("parent", "")
        return p if p else None
    return None

def get_level(hap: str) -> int:
    node = haplo_nodes.get(hap)
    return node["level"] if node else 99

# ── Read direct classification results as anchors ───────────────────────────────────────────
UNASSIGNED = {"Unassigned"}
anchors: dict[str, str] = {}   # haplogroup → mode
with open(INTER / "haplo_direct_classified.tsv", encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row["Mode"] not in UNASSIGNED:
            anchors[row["Haplogroup"]] = row["Mode"]

# Read all target haplogroups
all_haplos: list[str] = []
with open(INTER / "haplo_direct_classified.tsv", encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        all_haplos.append(row["Haplogroup"])

# Read count matrix for output count fields
count_matrix: dict[str, dict] = {}
with open(INTER / "haplo_count_matrix.tsv", encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        count_matrix[row["Haplogroup"]] = row

# ── Trace ancestors for unassigned haplogroups ─────────────────────────────────────────────────
# haplo → list[(mode, ancestor, distance, anchor_level)]
candidates: dict[str, list] = {}

for hap in all_haplos:
    if hap in anchors:
        continue  # already directly assigned; skip

    cur = hap
    found: list = []
    for dist in range(1, MAX_DIST + 1):
        parent = get_parent(cur)
        if not parent:
            break
        if parent in anchors:
            lvl = get_level(parent)
            if lvl >= MIN_ANCHOR_LEVEL:
                found.append((anchors[parent], parent, dist, lvl))
            # Continue upward; a closer valid anchor may exist, so do not stop at the first parent below the level threshold.
        cur = parent

    if found:
        candidates[hap] = found

print(f"Total unassigned haplogroups: {sum(1 for h in all_haplos if h not in anchors)}")
print(f"Phylogenetic candidates found: {len(candidates)}")

# ── Write all candidates ─────────────────────────────────────────────────────────────
with open(INTER / "candidates_phylo.tsv", "w", encoding="utf-8", newline="") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow(["Haplogroup", "Mode", "Ancestor", "Distance",
                     "Anchor_Level", "N_modes_hit"])
    for hap, hits in candidates.items():
        unique_modes = set(h[0] for h in hits)
        # Use the hit with shortest distance and highest level.
        best = min(hits, key=lambda x: (x[2], -x[3]))
        writer.writerow([hap, best[0], best[1], best[2],
                         best[3], len(unique_modes)])

print(f"Written: {INTER / 'candidates_phylo.tsv'}")

# Counts by mode
from collections import Counter
mode_cnt: Counter = Counter()
conflict_cnt = 0
for hap, hits in candidates.items():
    unique_modes = set(h[0] for h in hits)
    if len(unique_modes) > 1:
        conflict_cnt += 1
    best = min(hits, key=lambda x: (x[2], -x[3]))
    mode_cnt[best[0]] += 1

print("\nDistribution of phylogenetic candidates by mode:")
for m, n in sorted(mode_cnt.items(), key=lambda x: -x[1]):
    print(f"  {m}: {n}")
print(f"  Conflicts (hits in multiple modes): {conflict_cnt}")
