#!/usr/bin/env bash
# Master control script: assign geographic categories to mtDNA haplogroups
# Step 1-1: merge data and assign a geographic category to each sample
# Step 1-2: compute the frequency distribution of each haplogroup across geographic categories
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="$PROJECT_ROOT/conf/Config.yaml"

if [[ ! -f "$CONFIG_PATH" ]]; then
    echo "[ERROR] Config file not found: $CONFIG_PATH" >&2
    exit 1
fi

source "$PROJECT_ROOT/script/load_config.sh" "$CONFIG_PATH"

# Path resolution helper: expand relative paths relative to base_dir
resolve_path() {
    local raw_path="$1"
    if [[ "$raw_path" = /* ]]; then
        printf '%s\n' "$raw_path"
    else
        printf '%s\n' "$CFG_PROJECT_BASE_DIR/$raw_path"
    fi
}

# Check required configuration items
require_var() {
    local var_name="$1"
    if [[ -z "${!var_name:-}" ]]; then
        echo "[ERROR] Missing required config value: $var_name" >&2
        exit 1
    fi
}

require_var CFG_PROJECT_BASE_DIR
require_var CFG_TOOLS_PYTHON_BIN
require_var CFG_PATHS_PYTHON_DIR
require_var CFG_PATHS_ALTAIC_EXCEL
require_var CFG_PATHS_MOFANG_EXCEL
require_var CFG_PATHS_PROVINCE_TABLE
require_var CFG_PATHS_PHYLOTREE_JSON
require_var CFG_PATHS_OUTPUT_STEP1_TABLE
require_var CFG_PATHS_OUTPUT_STEP1_REPORT
require_var CFG_PATHS_OUTPUT_STEP2_TABLE
require_var CFG_PATHS_OUTPUT_STEP2_REPORT
require_var CFG_RUNTIME_ALTAIC_SHEET
require_var CFG_RUNTIME_MOFANG_SHEET
require_var CFG_RUNTIME_MIN_SAMPLE_COUNT
require_var CFG_RUNTIME_INCLUDE_DESCENDANTS
require_var CFG_RUNTIME_MIN_GEO_SAMPLES_FOR_PRIMARY

PYTHON_BIN=$(resolve_path "$CFG_TOOLS_PYTHON_BIN")
PYTHON_DIR=$(resolve_path "$CFG_PATHS_PYTHON_DIR")

ALTAIC_EXCEL=$(resolve_path "$CFG_PATHS_ALTAIC_EXCEL")
MOFANG_EXCEL=$(resolve_path "$CFG_PATHS_MOFANG_EXCEL")
PROVINCE_TABLE=$(resolve_path "$CFG_PATHS_PROVINCE_TABLE")
PHYLOTREE_JSON=$(resolve_path "$CFG_PATHS_PHYLOTREE_JSON")

STEP1_TABLE_DIR=$(resolve_path "$CFG_PATHS_OUTPUT_STEP1_TABLE")
STEP1_REPORT_DIR=$(resolve_path "$CFG_PATHS_OUTPUT_STEP1_REPORT")
STEP1_TEMP_DIR=$(resolve_path "$CFG_PATHS_TEMP_STEP1")

STEP2_TABLE_DIR=$(resolve_path "$CFG_PATHS_OUTPUT_STEP2_TABLE")
STEP2_REPORT_DIR=$(resolve_path "$CFG_PATHS_OUTPUT_STEP2_REPORT")
STEP2_TEMP_DIR=$(resolve_path "$CFG_PATHS_TEMP_STEP2")

# Merged sample table (step 1-1 output, step 1-2 input)
MERGED_TSV="$STEP1_TABLE_DIR/merged_samples_with_geo.tsv"

# Haplogroup frequency tables (step 1-2 output)
FREQ_TSV="$STEP2_TABLE_DIR/haplogroup_geo_frequency.tsv"
PRIMARY_TSV="$STEP2_TABLE_DIR/haplogroup_primary_geo.tsv"

# Create output and temp directories
mkdir -p "$STEP1_TABLE_DIR" "$STEP1_REPORT_DIR" "$STEP1_TEMP_DIR"
mkdir -p "$STEP2_TABLE_DIR" "$STEP2_REPORT_DIR" "$STEP2_TEMP_DIR"

echo "========================================"
echo " Step 1-1: Merge data & assign geographic categories"
echo "========================================"

"$PYTHON_BIN" "$PYTHON_DIR/1-1-merge_and_assign_geo.py" \
    --altaic-excel  "$ALTAIC_EXCEL" \
    --altaic-sheet  "$CFG_RUNTIME_ALTAIC_SHEET" \
    --mofang-excel  "$MOFANG_EXCEL" \
    --mofang-sheet  "$CFG_RUNTIME_MOFANG_SHEET" \
    --province-tsv  "$PROVINCE_TABLE" \
    --output-tsv    "$MERGED_TSV" \
    --report-txt    "$STEP1_REPORT_DIR/geo_assignment_report.txt"

echo ""
echo "========================================"
echo " Step 1-2: Compute haplogroup frequency distribution"
echo "========================================"

# Determine whether to include descendant haplogroups based on config
DESCENDANTS_FLAG="--include-descendants"
if [[ "$CFG_RUNTIME_INCLUDE_DESCENDANTS" == "false" ]]; then
    DESCENDANTS_FLAG="--no-descendants"
fi

"$PYTHON_BIN" "$PYTHON_DIR/1-2-compute_haplogroup_frequency.py" \
    --merged-tsv         "$MERGED_TSV" \
    --phylotree-json     "$PHYLOTREE_JSON" \
    --output-freq-tsv    "$FREQ_TSV" \
    --output-primary-tsv "$PRIMARY_TSV" \
    --report-txt         "$STEP2_REPORT_DIR/haplogroup_frequency_report.txt" \
    $DESCENDANTS_FLAG \
    --min-sample-count              "$CFG_RUNTIME_MIN_SAMPLE_COUNT" \
    --min-geo-samples-for-primary   "$CFG_RUNTIME_MIN_GEO_SAMPLES_FOR_PRIMARY"

echo ""
echo "[OK] Pipeline complete."
echo "     Merged sample table: $MERGED_TSV"
echo "     Frequency distribution table: $FREQ_TSV"
echo "     Primary geographic category table: $PRIMARY_TSV"
