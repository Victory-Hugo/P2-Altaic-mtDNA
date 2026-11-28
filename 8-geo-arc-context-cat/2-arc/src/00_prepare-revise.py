"""
Preprocessing script: a more conservative workflow for haplogroup and subsistence-mode counts

Core principles:
1. Normalize haplogroup names.
2. Do not directly force Simplified_Culture into a subsistence mode.
3. Prioritize the manually curated table; rule inference is only a candidate classification.
4. Only classifications with countable=True enter the main count matrix.
5. Write all low-confidence, broad-label, missing-label, and rule-inferred entries to the review table.

Optional manually curated table: data/culture_mode_curated.tsv
Recommended columns:
Simplified_Culture	Subsistence_Mode	Confidence	Countable	Note

Notes:
- Use high, medium, low, or unknown for Confidence.
- Use 1 or 0 for Countable.
- Set Countable to 1 only after manual confirmation.
"""

from __future__ import annotations

import csv
import json
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
INTER = ROOT / "intermediate"
INTER.mkdir(exist_ok=True)

RAW_TABLE = DATA / "2-ancient_dna_raw.tsv"
SUPPLEMENT_TABLE = DATA / "3-ancient_dna_supplement.tsv"
SUMMARY_TABLE = DATA / "1-summary.tsv"
PHYLOTREE_INDEX = DATA / "phylotree_index_withacc_v17.2.json"
CURATED_CULTURE_TABLE = DATA / "culture_mode_curated.tsv"

# Subsistence modes interpreted in the main analysis.
# Note: the previous Western Siberian nomadic populations category was too narrow and potentially misleading.
# Use the broader and more conservative Inner Asian pastoralist or steppe populations category instead.
COUNTED_MODES = [
    "Near Eastern farming populations",
    "Northern millet farming populations",
    "Southern rice farming populations",
    "Siberian hunter-gatherer populations",
    "Inner Asian pastoralist or steppe populations",
]

NON_COUNTED_MODES = [
    "Ambiguous",
    "Unclassified",
    "Supplement_only",
]

ALL_MODES = COUNTED_MODES + NON_COUNTED_MODES

MODE_ABBR = {
    "Near Eastern farming populations": "NE",
    "Northern millet farming populations": "NM",
    "Southern rice farming populations": "SR",
    "Siberian hunter-gatherer populations": "SHG",
    "Inner Asian pastoralist or steppe populations": "IASP",
    "Ambiguous": "Ambiguous",
    "Unclassified": "Unclassified",
    "Supplement_only": "Supplement_only",
}

VALID_CONFIDENCE = {"high", "medium", "low", "unknown"}

# By default, only high and medium confidence entries enter the main count matrix.
# For a more conservative run, keep only {"high"}.
DEFAULT_COUNTABLE_CONFIDENCE = {"high", "medium"}

MISSING_CULTURE = {"", "-", "?", "..", "NA", "N/A", "na", "n/a"}

# ── 1. Load PhyloTree input_corrections ──────────────────────────────────────
with open(PHYLOTREE_INDEX, encoding="utf-8") as f:
    phylo = json.load(f)

input_corrections: dict[str, str] = phylo.get("input_corrections", {})

# Conservative format check: only test whether the value looks like a haplogroup name, not whether it is phylogenetically valid.
VALID_HAPLO_RE = re.compile(r"^[A-Z][0-9A-Za-z'*+!@#_().-]*$")
INVALID_HAPLO_STRINGS = {
    "",
    "n/a",
    "na",
    "pre",
    "two lineages",
    "-",
    "?",
    "unknown",
    "undetermined",
}


def normalize_haplo(raw: str | None) -> str | None:
    """Normalize haplogroup names. Return None for invalid values or values that cannot be used safely."""
    if raw is None:
        return None

    s = raw.strip()
    if not s or s.lower() in INVALID_HAPLO_STRINGS:
        return None

    # Do not auto-select when there are obvious multiple candidates.
    # For example, treat "H1 or H3", "H1;H3", and "H1/H3" as uncertain.
    if re.search(r"\b(or|and)\b", s, flags=re.IGNORECASE) or any(x in s for x in [";", ",", "/"]):
        return None

    if s in input_corrections:
        s = input_corrections[s]

    s = s.strip()
    if not s or not VALID_HAPLO_RE.match(s):
        return None

    return s


# ── 2. Simplified_Culture -> subsistence-mode classification ──────────────────────────────────────
@dataclass(frozen=True)
class CultureClassification:
    mode: str
    confidence: str
    basis: str
    rule: str
    needs_review: bool
    countable: bool

    def __post_init__(self) -> None:
        if self.mode not in ALL_MODES:
            raise ValueError(f"Unknown subsistence mode: {self.mode}")
        if self.confidence not in VALID_CONFIDENCE:
            raise ValueError(f"Unknown confidence: {self.confidence}")


@dataclass(frozen=True)
class HaploRecord:
    haplogroup: str
    mode: str
    date_bp: int
    confidence: str
    countable: bool
    culture: str
    source: str


def parse_bool(value: str | None, default: bool = False) -> bool:
    if value is None:
        return default
    s = value.strip().lower()
    if s in {"1", "true", "yes", "y", "count", "countable"}:
        return True
    if s in {"0", "false", "no", "n", "uncount", "not_countable"}:
        return False
    return default


def startswith_any(text: str, prefixes: tuple[str, ...]) -> bool:
    return any(text.startswith(prefix) for prefix in prefixes)


def make_classification(
    mode: str,
    confidence: str,
    basis: str,
    rule: str,
    needs_review: bool,
    countable: bool | None = None,
) -> CultureClassification:
    if countable is None:
        countable = confidence in DEFAULT_COUNTABLE_CONFIDENCE and mode in COUNTED_MODES
    return CultureClassification(
        mode=mode,
        confidence=confidence,
        basis=basis,
        rule=rule,
        needs_review=needs_review,
        countable=countable,
    )


def load_curated_culture_map(path: Path) -> dict[str, CultureClassification]:
    """
    Read the manually curated table.
    If the file is absent, return an empty mapping so the script can still run.
    """
    if not path.exists():
        return {}

    curated: dict[str, CultureClassification] = {}
    with open(path, encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = {"Simplified_Culture", "Subsistence_Mode"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"The manually curated table is missing columns: {', '.join(sorted(missing))}")

        for row in reader:
            culture = (row.get("Simplified_Culture") or "").strip()
            mode = (row.get("Subsistence_Mode") or "").strip()
            if not culture:
                continue
            if mode not in ALL_MODES:
                raise ValueError(f"The manually curated table contains an unknown subsistence mode: {culture} -> {mode}")

            confidence = (row.get("Confidence") or "high").strip().lower()
            if confidence not in VALID_CONFIDENCE:
                raise ValueError(f"The manually curated table contains an unknown confidence value: {culture} -> {confidence}")

            countable = parse_bool(row.get("Countable"), default=(confidence in DEFAULT_COUNTABLE_CONFIDENCE and mode in COUNTED_MODES))
            note = (row.get("Note") or "manual curated classification").strip()

            curated[culture] = make_classification(
                mode=mode,
                confidence=confidence,
                basis="curated",
                rule=note,
                needs_review=False,
                countable=countable,
            )

    return curated


CURATED_CULTURE_MAP = load_curated_culture_map(CURATED_CULTURE_TABLE)


# These sets are only conservative rule candidates and do not replace manual curation.
SIBERIAN_HG_EXACT = {
    "AfontovaGora",
    "ANE",
    "Beringia",
    "Beringia_East",
    "Beringia_West",
    "Russia_East_HG",
    "Russia_West_HG",
    "Siberia_Kolyma_HG",
    "Siberia_Trans_Baikal_HG",
}

BAIKAL_CONTEXT = {
    "Siberia_Cis_Baikal_EN",
    "Siberia_Cis_Baikal_N",
    "Siberia_Cis_Baikal_LN",
    "Siberia_Cis_Baikal_EBA",
    "Siberia_Cis_Baikal_BA",
    "Siberia_Trans_Baikal_N",
    "UstBelaya_N",
    "UstBelaya_EBA",
}

STEPPE_OR_INNER_ASIAN_EXACT = {
    "Afanasievo",
    "Afanasievo?",
    "Andronovo",
    "Andronovo_Alakul",
    "Catacomb",
    "Catacomb_North_Caucasus",
    "Saka",
    "Scythian",
    "Wusun",
    "Xiongnu",
}

# Labels that are too broad or are not subsistence categories themselves.
BROAD_OR_NON_SUBSISTENCE_LABELS = {
    "Han",
    "Han_Western",
    "Hmong_Mien",
    "Austronesian",
    "Austro-Asiatic",
    "Asia_East_EN",
    "Asia_East_MN",
    "Asia_East_N",
    "Asia_East_LN",
    "Asia_East_BA",
    "Asia_East_IA",
    "Asia_East_EIA",
    "Asia_East_MA",
    "China_EN",
    "China_MN",
    "China_N",
    "China_Neolithic",
    "China_LN",
    "China_LN_BA",
    "China_BA",
    "China_IA",
    "China_LBA",
    "China_MA",
    "China_Historical",
    "China_Sui",
    "China_Quin",
    "China_Xianbei",
}


def classify_culture(culture: str | None) -> CultureClassification:
    """
    Convert Simplified_Culture to a conservative classification.
    Return confidence, rule source, and whether the entry enters the main matrix.
    """
    c = (culture or "").strip()

    if c in MISSING_CULTURE:
        return make_classification(
            mode="Unclassified",
            confidence="unknown",
            basis="missing",
            rule="missing or placeholder culture label",
            needs_review=True,
            countable=False,
        )

    # Manual curation has the highest priority.
    if c in CURATED_CULTURE_MAP:
        return CURATED_CULTURE_MAP[c]

    # Broad labels that should not be automatically interpreted as subsistence modes.
    if c in BROAD_OR_NON_SUBSISTENCE_LABELS:
        return make_classification(
            mode="Unclassified",
            confidence="unknown",
            basis="broad_label",
            rule="broad ethnic, linguistic, regional, or historical label",
            needs_review=True,
            countable=False,
        )

    # Natufian should not be directly classified as agricultural.
    if c == "Natufian":
        return make_classification(
            mode="Ambiguous",
            confidence="unknown",
            basis="ambiguous",
            rule="Natufian should not be automatically treated as farming",
            needs_review=True,
            countable=False,
        )

    # Explicit North Asian or Siberian hunter-gatherer labels.
    if (
        c in SIBERIAN_HG_EXACT
        or c.startswith("Beringia_")
        or re.match(r"^Siberia_.*_HG$", c)
    ):
        return make_classification(
            mode="Siberian hunter-gatherer populations",
            confidence="medium",
            basis="rule",
            rule="explicit Siberian or northern Eurasian hunter-gatherer label",
            needs_review=False,
        )

    # HG labels from other regions are not automatically assigned to Siberian hunter-gatherer.
    if c.endswith("_HG"):
        return make_classification(
            mode="Ambiguous",
            confidence="unknown",
            basis="ambiguous",
            rule="hunter-gatherer label outside Siberian or northern Eurasian scope",
            needs_review=True,
            countable=False,
        )

    # Baikal-related labels can be candidates but do not enter the main counts by default.
    if c in BAIKAL_CONTEXT:
        return make_classification(
            mode="Siberian hunter-gatherer populations",
            confidence="low",
            basis="rule",
            rule="Baikal regional and period label, requires contextual review",
            needs_review=True,
            countable=False,
        )

    # Near Eastern agriculture receives medium confidence only for explicit Neolithic or related agricultural contexts.
    if (
        startswith_any(c, ("Anatolia_N", "Anatolia_ChL", "Levant_N", "Iran_N", "Zagros_N"))
        or startswith_any(c, ("PPNA", "PPNB"))
        or c in {"Neolithic_Levant"}
    ):
        return make_classification(
            mode="Near Eastern farming populations",
            confidence="medium",
            basis="rule",
            rule="Near Eastern Neolithic or related farming label",
            needs_review=True,
        )

    # Broader Near Eastern, Caucasus, and Iranian labels are not counted directly.
    if startswith_any(
        c,
        (
            "Anatolia_",
            "Levant_",
            "Iran_",
            "Armenia_",
            "Caucasus_",
            "Israel_",
            "Jordan_",
            "Syria_",
            "Iraq_",
            "Zagros_",
        ),
    ):
        return make_classification(
            mode="Near Eastern farming populations",
            confidence="low",
            basis="rule",
            rule="Near Eastern, Iranian, or Caucasus label without explicit farming context",
            needs_review=True,
            countable=False,
        )

    # Steppe and Inner Asian labels. Use a broader category name to avoid forcing them into Western Siberian nomadic groups.
    if (
        c in STEPPE_OR_INNER_ASIAN_EXACT
        or startswith_any(c, ("Steppe_", "Steppe_Central_", "Kazakhstan_", "Altai_"))
        or startswith_any(c, ("Asia_CC_", "Asia_EC_", "Asia_WC_", "Asia_Central_"))
        or c.startswith("Siberia_West_")
        or (c.startswith("Siberia_Yakutia_") and not c.endswith("_HG"))
    ):
        return make_classification(
            mode="Inner Asian pastoralist or steppe populations",
            confidence="medium",
            basis="rule",
            rule="steppe, Inner Asian, Altai, Kazakhstan, or western Siberian label",
            needs_review=True,
        )

    # Botai and BMAC are not directly merged into steppe pastoralism.
    if c in {"Botai", "BMAC"}:
        return make_classification(
            mode="Ambiguous",
            confidence="unknown",
            basis="ambiguous",
            rule="complex or debated subsistence context, do not auto-count",
            needs_review=True,
            countable=False,
        )

    # Northern China-related labels are only low-confidence candidates.
    # Whether they indicate millet farming requires manual confirmation with culture and period context.
    if (
        c.startswith("China_North_")
        or c.startswith("China_West_")
        or c in {"China_Hongshan", "China_DiQiang", "China_Upper_Xiajiadan"}
    ):
        return make_classification(
            mode="Northern millet farming populations",
            confidence="low",
            basis="rule",
            rule="northern or western China label, millet farming requires manual confirmation",
            needs_review=True,
            countable=False,
        )

    # Southern and eastern China-related labels are only low-confidence candidates.
    # Whether they indicate rice farming requires manual confirmation with culture and period context.
    if c.startswith("China_South_") or c.startswith("China_East_") or startswith_any(c, ("Asia_SE_", "Asia_South_East_")):
        return make_classification(
            mode="Southern rice farming populations",
            confidence="low",
            basis="rule",
            rule="southern, eastern, or Southeast Asian label, rice farming requires manual confirmation",
            needs_review=True,
            countable=False,
        )

    return make_classification(
        mode="Unclassified",
        confidence="unknown",
        basis="unclassified",
        rule="no reliable rule matched",
        needs_review=True,
        countable=False,
    )


def safe_int_date_bp(value: str | None) -> int:
    try:
        return int(float(value or 0))
    except ValueError:
        return 0


# ── 3. Collect all sample records ────────────────────────────────────────────────────────
records: list[HaploRecord] = []

with open(RAW_TABLE, encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        hap = normalize_haplo(row.get("mtDNA"))
        if not hap:
            continue

        culture = (row.get("Simplified_Culture") or "").strip()
        cls = classify_culture(culture)
        date = safe_int_date_bp(row.get("Date_BP"))

        records.append(
            HaploRecord(
                haplogroup=hap,
                mode=cls.mode,
                date_bp=date,
                confidence=cls.confidence,
                countable=cls.countable,
                culture=culture,
                source="raw",
            )
        )

# The supplement table has no reliable Simplified_Culture field.
# Use it to record haplogroup presence, but do not include it in any subsistence-mode counts.
if SUPPLEMENT_TABLE.exists():
    with open(SUPPLEMENT_TABLE, encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            hap = normalize_haplo(row.get("Haplogroup"))
            if not hap:
                continue
            records.append(
                HaploRecord(
                    haplogroup=hap,
                    mode="Supplement_only",
                    date_bp=0,
                    confidence="unknown",
                    countable=False,
                    culture="",
                    source="supplement",
                )
            )

print(f"Total valid records: {len(records)}")
print(f"Manually curated culture entries: {len(CURATED_CULTURE_MAP)}")


# ── 4. Read target haplogroups ──────────────────────────────────────────────────────────
def unique_preserve_order(items: list[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for x in items:
        if x not in seen:
            seen.add(x)
            out.append(x)
    return out


target_haplos_raw: list[str] = []
with open(SUMMARY_TABLE, encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        hap = normalize_haplo(row.get("Haplogroup"))
        if hap:
            target_haplos_raw.append(hap)

target_haplos = unique_preserve_order(target_haplos_raw)
print(f"Total target haplogroups: {len(target_haplos)}")


# ── 5. Write culture classification and review tables ──────────────────────────────────────────────────
all_cultures: set[str] = set()
with open(RAW_TABLE, encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        all_cultures.add((row.get("Simplified_Culture") or "").strip())

culture_map_path = INTER / "culture_mode_map.tsv"
culture_review_path = INTER / "culture_mode_review.tsv"

culture_header = [
    "Simplified_Culture",
    "Subsistence_Mode",
    "Confidence",
    "Basis",
    "Rule",
    "Needs_Review",
    "Countable",
]

with open(culture_map_path, "w", encoding="utf-8", newline="") as f_map, open(
    culture_review_path, "w", encoding="utf-8", newline=""
) as f_review:
    map_writer = csv.writer(f_map, delimiter="\t")
    review_writer = csv.writer(f_review, delimiter="\t")
    map_writer.writerow(culture_header)
    review_writer.writerow(culture_header)

    for c in sorted(all_cultures):
        cls = classify_culture(c)
        row = [
            c,
            cls.mode,
            cls.confidence,
            cls.basis,
            cls.rule,
            int(cls.needs_review),
            int(cls.countable),
        ]
        map_writer.writerow(row)
        if cls.needs_review or not cls.countable:
            review_writer.writerow(row)

print(f"Culture classification table written: {culture_map_path}")
print(f"Culture review table written: {culture_review_path}")


# ── 6. Build count matrix ────────────────────────────────────────────────────────────
count_matrix: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
non_counted_records: dict[str, int] = defaultdict(int)
all_observed_records: dict[str, int] = defaultdict(int)

# haplo → Earliest appearing countable mode. Larger date_bp means older.
earliest_counted_mode: dict[str, tuple[int, str]] = {}

for rec in records:
    all_observed_records[rec.haplogroup] += 1

    if not rec.countable:
        non_counted_records[rec.haplogroup] += 1
        continue

    if rec.mode not in COUNTED_MODES:
        non_counted_records[rec.haplogroup] += 1
        continue

    count_matrix[rec.haplogroup][rec.mode] += 1

    if rec.date_bp > 0:
        old = earliest_counted_mode.get(rec.haplogroup)
        if old is None or rec.date_bp > old[0]:
            earliest_counted_mode[rec.haplogroup] = (rec.date_bp, rec.mode)


matrix_path = INTER / "haplo_count_matrix.tsv"
with open(matrix_path, "w", encoding="utf-8", newline="") as f:
    writer = csv.writer(f, delimiter="\t")
    header = [
        "Haplogroup",
        *COUNTED_MODES,
        "Total",
        "Earliest_Mode",
        "Earliest_Date_BP",
        "Non_counted_records",
        "All_observed_records",
    ]
    writer.writerow(header)

    for hap in target_haplos:
        counts = count_matrix.get(hap, {})
        row_counts = [counts.get(m, 0) for m in COUNTED_MODES]
        total = sum(row_counts)
        earliest_date, earliest_mode = earliest_counted_mode.get(hap, (0, ""))
        writer.writerow(
            [
                hap,
                *row_counts,
                total,
                earliest_mode,
                earliest_date if earliest_date > 0 else "",
                non_counted_records.get(hap, 0),
                all_observed_records.get(hap, 0),
            ]
        )

print(f"Count matrix written: {matrix_path}")


# ── 7. Write record-level classification details for traceability ──────────────────────────────────────────
record_detail_path = INTER / "haplo_record_classification_detail.tsv"
with open(record_detail_path, "w", encoding="utf-8", newline="") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow(
        [
            "Haplogroup",
            "Source",
            "Simplified_Culture",
            "Date_BP",
            "Subsistence_Mode",
            "Confidence",
            "Countable",
        ]
    )
    for rec in records:
        writer.writerow(
            [
                rec.haplogroup,
                rec.source,
                rec.culture,
                rec.date_bp if rec.date_bp > 0 else "",
                rec.mode,
                rec.confidence,
                int(rec.countable),
            ]
        )

print(f"Record-level classification details written: {record_detail_path}")


# ── 8. Summary statistics ────────────────────────────────────────────────────────────────
raw_mode_counts: Counter[str] = Counter()
raw_confidence_counts: Counter[str] = Counter()
raw_review_count = 0
raw_countable_count = 0

with open(RAW_TABLE, encoding="utf-8") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        hap = normalize_haplo(row.get("mtDNA"))
        if not hap:
            continue
        cls = classify_culture(row.get("Simplified_Culture"))
        raw_mode_counts[cls.mode] += 1
        raw_confidence_counts[cls.confidence] += 1
        raw_review_count += int(cls.needs_review)
        raw_countable_count += int(cls.countable)

print("\nRaw table classification statistics:")
for mode, cnt in raw_mode_counts.most_common():
    print(f"  {mode}: {cnt}")

print("\nRaw table confidence statistics:")
for confidence, cnt in raw_confidence_counts.most_common():
    print(f"  {confidence}: {cnt}")

print(f"\nCountable records in raw table: {raw_countable_count}")
print(f"Raw-table records requiring review: {raw_review_count}")
print(f"Suggested first review target: {culture_review_path}")
