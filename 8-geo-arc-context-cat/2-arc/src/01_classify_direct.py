"""
Direct classification script:
Rule A: exclusivity - this haplogroup count >= 2 and 100% of records are in one mode
Rule B: dominance - one mode count >= 3 and accounts for the total count >= 60%
Rule C: first appearance - one mode count >= 2 and is the oldest mode
otherwise mark as Unassigned
"""

import csv
from pathlib import Path

ROOT = Path(__file__).parent.parent
INTER = ROOT / "intermediate"

MODES = [
    "Near Eastern farming populations",
    "Northern millet farming populations",
    "Southern rice farming populations",
    "Siberian hunter-gatherer populations",
    "Western Siberian nomadic populations",
    "Other",
]


def classify_direct(row: dict) -> tuple[str, str]:
    """Return (mode, rule), where rule is A/B/C/Unassigned."""
    total = int(row["Total"])
    if total == 0:
        return "Unassigned", "no_data"

    non_other_modes = [m for m in MODES if m != "Other"]
    counts = {m: int(row[m]) for m in MODES}

    # Consider only counts from non-Other modes.
    non_other_total = sum(counts[m] for m in non_other_modes)

    if non_other_total == 0:
        return "Unassigned", "only_other"

    # Rule A: exclusivity (count >= 2, and all non-Other samples are in this mode)
    for m in non_other_modes:
        if counts[m] >= 2 and counts[m] == non_other_total:
            return m, "A"

    # Rule B: dominance (count >= 3, accounting for >= 60% of the non-Other total)
    best_mode = max(non_other_modes, key=lambda m: counts[m])
    best_count = counts[best_mode]
    if best_count >= 3 and best_count / non_other_total >= 0.60:
        return best_mode, "B"

    # Rule C: first appearance (oldest mode, count >= 2)
    earliest = row.get("Earliest_Mode", "")
    if earliest and earliest in non_other_modes and counts[earliest] >= 2:
        return earliest, "C"

    return "Unassigned", "conflict"


results = []
with open(INTER / "haplo_count_matrix.tsv", encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        mode, rule = classify_direct(row)
        results.append({
            "Haplogroup": row["Haplogroup"],
            "Mode": mode,
            "Rule": rule,
            "Count_assigned": row.get(mode, 0) if mode != "Unassigned" else 0,
            "Total": row["Total"],
        })

# Output
with open(INTER / "haplo_direct_classified.tsv", "w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=["Haplogroup", "Mode", "Rule", "Count_assigned", "Total"],
                            delimiter="\t")
    writer.writeheader()
    writer.writerows(results)

# Statistics
from collections import Counter
rule_cnt = Counter(r["Rule"] for r in results)
mode_cnt = Counter(r["Mode"] for r in results if r["Mode"] != "Unassigned")

print("Direct classification results:")
print(f"  Total: {len(results)}")
print(f"  Assigned: {sum(1 for r in results if r['Mode'] != 'Unassigned')}")
print(f"  Unassigned: {sum(1 for r in results if r['Mode'] == 'Unassigned')}")
print()
print("Counts by rule:")
for rule, cnt in sorted(rule_cnt.items()):
    print(f"  {rule}: {cnt}")
print()
print("Counts by mode (assigned only):")
for mode, cnt in sorted(mode_cnt.items(), key=lambda x: -x[1]):
    print(f"  {mode}: {cnt}")
