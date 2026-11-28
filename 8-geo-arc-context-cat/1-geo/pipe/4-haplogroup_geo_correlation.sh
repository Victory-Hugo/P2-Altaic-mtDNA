#!/usr/bin/env bash
# Master control script: draw scatter plots correlating haplogroup geographic categories
# with geographic factors in Altaic-speaking populations.
# Step 4-1: R draws Pearson correlation plots of longitude/elevation/latitude
# against haplogroup frequency for each geographic category.
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="$PROJECT_ROOT/conf/Config.yaml"

if [[ ! -f "$CONFIG_PATH" ]]; then
    echo "[ERROR] Config file not found: $CONFIG_PATH" >&2
    exit 1
fi

source "$PROJECT_ROOT/script/load_config.sh" "$CONFIG_PATH"

resolve_path() {
    local raw_path="$1"
    if [[ "$raw_path" = /* ]]; then
        printf '%s\n' "$raw_path"
    else
        printf '%s\n' "$CFG_PROJECT_BASE_DIR/$raw_path"
    fi
}

require_var() {
    local var_name="$1"
    if [[ -z "${!var_name:-}" ]]; then
        echo "[ERROR] Missing required config value: $var_name" >&2
        exit 1
    fi
}

require_var CFG_PROJECT_BASE_DIR
require_var CFG_TOOLS_RSCRIPT_BIN
require_var CFG_PATHS_SRC_DIR
require_var CFG_PATHS_MERGED_SAMPLES_TSV
require_var CFG_PATHS_HAPLOGROUP_PRIMARY_GEO
require_var CFG_PATHS_TIF_DEM
require_var CFG_PATHS_OUTPUT_STEP4_TABLE
require_var CFG_PATHS_OUTPUT_STEP4_FIGURE
require_var CFG_PATHS_OUTPUT_STEP4_REPORT
require_var CFG_RUNTIME_MIN_POPULATION_SIZE

RSCRIPT_BIN="$CFG_TOOLS_RSCRIPT_BIN"
SRC_DIR=$(resolve_path "$CFG_PATHS_SRC_DIR")
MERGED_TSV=$(resolve_path "$CFG_PATHS_MERGED_SAMPLES_TSV")
PRIMARY_GEO_TSV=$(resolve_path "$CFG_PATHS_HAPLOGROUP_PRIMARY_GEO")
TIF_DEM="$CFG_PATHS_TIF_DEM"
OUTPUT_TABLE_DIR=$(resolve_path "$CFG_PATHS_OUTPUT_STEP4_TABLE")
OUTPUT_FIGURE_DIR=$(resolve_path "$CFG_PATHS_OUTPUT_STEP4_FIGURE")
OUTPUT_REPORT_DIR=$(resolve_path "$CFG_PATHS_OUTPUT_STEP4_REPORT")

echo "========================================"
echo " Step 4-1: Haplogroup geographic category vs. geographic factor correlation plot"
echo "========================================"

"$RSCRIPT_BIN" "$SRC_DIR/4-1-haplogroup_geo_correlation.R" \
    --merged-tsv        "$MERGED_TSV" \
    --primary-tsv       "$PRIMARY_GEO_TSV" \
    --elevation-tif     "$TIF_DEM" \
    --output-figure-dir "$OUTPUT_FIGURE_DIR" \
    --output-table-dir  "$OUTPUT_TABLE_DIR" \
    --output-report-dir    "$OUTPUT_REPORT_DIR" \
    --min-population-size  "$CFG_RUNTIME_MIN_POPULATION_SIZE"

echo ""
echo "[OK] Step 4 complete."
echo "     Figure output: $OUTPUT_FIGURE_DIR"
echo "     Table output: $OUTPUT_TABLE_DIR"
