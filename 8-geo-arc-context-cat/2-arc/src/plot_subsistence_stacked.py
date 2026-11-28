"""
Draw a stacked bar chart of subsistence-mode contributions by Population_Province (China)
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

# ── Editable vector fonts ────────────────────────────────────────────────────────────
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["svg.fonttype"] = "none"

ROOT = Path(__file__).parent.parent
META = ROOT / "meta"
OUTPUT = ROOT / "output"
AGENT = ROOT / ".agent"

# ── 1. Read color configuration ────────────────────────────────────────────────────────────
colors: dict[str, str] = {}
with open(AGENT / "color.tsv", encoding="utf-8") as f:
    for row in csv.reader(f, delimiter="\t"):
        if len(row) >= 2:
            colors[row[0].strip()] = row[1].strip()

MODES_ORDER = [
    "Siberian hunter-gatherer populations",
    "Western Siberian nomadic populations",
    "Northern millet farming populations",
    "Near Eastern farming populations",
    "Southern rice farming populations",
    "Other",
]

# ── 2. Read subsistence-mode classification table ──────────────────────────────────────────────────────
mode_map: dict[str, str] = {}
with open(META / "1-summary.tsv", encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        hap = row["Haplogroup"].strip()
        mode = row.get("Subsistence_Mode", "Other").strip() or "Other"
        mode_map[hap] = mode

# ── 3. Read mitochondrial data and filter China records ─────────────────────────────────────────────
# pop → {mode: count}
pop_counts: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))

with open(META / "mtDNA_Altaic.tsv", encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        if row.get("Country", "").strip() != "China":
            continue
        pop = row.get("Population_Province", "").strip()
        hap = row.get("Haplogroup", "").strip()
        mode = mode_map.get(hap, "Other")
        pop_counts[pop][mode] += 1

# ── 4. Sort by population prefix and then province ────────────────────────────────────────────
def sort_key(pop: str) -> tuple:
    parts = pop.split("_", 1)
    ethnic = parts[0]
    province = parts[1] if len(parts) > 1 else ""
    order = {"Kazakh": 0, "Mongolian": 1, "Manchu": 2}
    return (order.get(ethnic, 99), province)

populations = sorted(
    [p for p in pop_counts if sum(pop_counts[p].values()) >= 20],
    key=sort_key,
)
n_pops = len(populations)

# ── 5. Build proportion matrix ────────────────────────────────────────────────────────────
prop_matrix: dict[str, list[float]] = {m: [] for m in MODES_ORDER}
for pop in populations:
    total = sum(pop_counts[pop].values())
    for m in MODES_ORDER:
        prop_matrix[m].append(pop_counts[pop].get(m, 0) / total if total > 0 else 0.0)

# ── 6. Plot ───────────────────────────────────────────────────────────────────
fig_width = max(20, n_pops * 0.32 + 3)
fig, ax = plt.subplots(figsize=(fig_width, 5))

x = np.arange(n_pops)
bar_width = 0.75
bottoms = np.zeros(n_pops)

bars = []
for mode in MODES_ORDER:
    vals = np.array(prop_matrix[mode])
    b = ax.bar(
        x, vals, bar_width,
        bottom=bottoms,
        color=colors.get(mode, "#999999"),
        linewidth=0,
        label=mode,
    )
    bars.append(b)
    bottoms += vals

# ── Separators between populations ─────────────────────────────────────────────────────
ethnic_prev = None
for i, pop in enumerate(populations):
    ethnic = pop.split("_")[0]
    if ethnic_prev and ethnic != ethnic_prev:
        ax.axvline(x=i - 0.5, color="white", linewidth=1.5, zorder=5)
    ethnic_prev = ethnic

# ── x-axis labels ─────────────────────────────────────────────────────────────────
ax.set_xticks(x)
ax.set_xticklabels(
    populations,
    rotation=90,
    ha="center",
    fontsize=7,
)

ax.set_xlim(-0.6, n_pops - 0.4)
ax.set_ylim(0, 1.0)
ax.set_ylabel("Proportion", fontsize=9)
ax.set_xlabel("Population_Province (China)", fontsize=9)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.tick_params(axis="y", labelsize=8)

# ── Legend ─────────────────────────────────────────────────────────────────────
legend_patches = [
    mpatches.Patch(color=colors.get(m, "#999999"), label=m)
    for m in MODES_ORDER
]
ax.legend(
    handles=legend_patches,
    title="Subsistence mode",
    title_fontsize=8,
    fontsize=7.5,
    loc="upper left",
    bbox_to_anchor=(1.01, 1.0),
    frameon=False,
    handlelength=1.2,
    handleheight=0.9,
    borderaxespad=0,
)

plt.tight_layout(pad=1.0)

# ── Save ─────────────────────────────────────────────────────────────────────
out_pdf = OUTPUT / "subsistence_stacked_china.pdf"
out_png = OUTPUT / "subsistence_stacked_china.png"
fig.savefig(out_pdf, bbox_inches="tight", dpi=300)
fig.savefig(out_png, bbox_inches="tight", dpi=150)
print(f"Saved: {out_pdf}")
print(f"Saved: {out_png}")
plt.close(fig)
