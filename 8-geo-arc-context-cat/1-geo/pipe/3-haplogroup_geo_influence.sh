#!/usr/bin/env bash
# Master control script: compute the degree of geographic-source haplogroup influence
# for each population and produce publication-quality R visualizations.
# Step 3-1: compute geographic source proportion tables by grouping dimension (Python)
# Step 3-2: draw Python stacked bar chart (quick preview)
# Step 3-3: prepare long-format and map wide-format data for R visualization (Python)
# Step 3-4: draw publication-quality R stacked bar chart
# Step 3-5: draw R province-level pie-chart map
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
require_var CFG_TOOLS_RSCRIPT_BIN
require_var CFG_PATHS_PYTHON_DIR
require_var CFG_PATHS_SRC_DIR
require_var CFG_PATHS_ALTAIC_EXCEL
require_var CFG_PATHS_HAPLOGROUP_PRIMARY_GEO
require_var CFG_PATHS_PROVINCE_TABLE
require_var CFG_PATHS_COLOR_TSV
require_var CFG_PATHS_TIF_DEM
require_var CFG_PATHS_SHP_PROVINCE
require_var CFG_PATHS_SHP_DASHLINE
require_var CFG_PATHS_OUTPUT_STEP3_TABLE
require_var CFG_PATHS_OUTPUT_STEP3_FIGURE
require_var CFG_RUNTIME_ALTAIC_SHEET
require_var CFG_RUNTIME_ALTAIC_NEW_SAMPLE_COL
require_var CFG_RUNTIME_ALTAIC_NEW_SAMPLE_VAL
require_var CFG_RUNTIME_MIN_POPULATION_SIZE
require_var CFG_RUNTIME_DEM_AGGREGATE_FACT
require_var CFG_RUNTIME_PIE_SIZE_MIN
require_var CFG_RUNTIME_PIE_SIZE_MAX
require_var CFG_RUNTIME_CHINA_XMIN
require_var CFG_RUNTIME_CHINA_XMAX
require_var CFG_RUNTIME_CHINA_YMIN
require_var CFG_RUNTIME_CHINA_YMAX

# Resolve paths
PYTHON_BIN="$CFG_TOOLS_PYTHON_BIN"
RSCRIPT_BIN="$CFG_TOOLS_RSCRIPT_BIN"
PYTHON_DIR=$(resolve_path "$CFG_PATHS_PYTHON_DIR")
SRC_DIR=$(resolve_path "$CFG_PATHS_SRC_DIR")
ALTAIC_EXCEL=$(resolve_path "$CFG_PATHS_ALTAIC_EXCEL")
PRIMARY_GEO_TSV=$(resolve_path "$CFG_PATHS_HAPLOGROUP_PRIMARY_GEO")
PROVINCE_TSV=$(resolve_path "$CFG_PATHS_PROVINCE_TABLE")
COLOR_TSV=$(resolve_path "$CFG_PATHS_COLOR_TSV")
TIF_DEM="$CFG_PATHS_TIF_DEM"           # DEM is an absolute path, use directly
SHP_PROVINCE="$CFG_PATHS_SHP_PROVINCE" # shp is an absolute path, use directly
SHP_DASHLINE="$CFG_PATHS_SHP_DASHLINE" # shp is an absolute path, use directly
OUTPUT_TABLE_DIR=$(resolve_path "$CFG_PATHS_OUTPUT_STEP3_TABLE")
OUTPUT_FIGURE_DIR=$(resolve_path "$CFG_PATHS_OUTPUT_STEP3_FIGURE")

echo "============================================================"
echo " Step 3: Haplogroup geographic-source influence analysis and visualization"
echo "============================================================"
echo "  Python       : $PYTHON_BIN"
echo "  Rscript      : $RSCRIPT_BIN"
echo "  Excel input  : $ALTAIC_EXCEL"
echo "  Geo category table: $PRIMARY_GEO_TSV"
echo "  Table output dir  : $OUTPUT_TABLE_DIR"
echo "  Figure output dir : $OUTPUT_FIGURE_DIR"
echo "  Min sample size   : $CFG_RUNTIME_MIN_POPULATION_SIZE"
echo "============================================================"

# ─────────────────────────────────────────────
# Step 3-1: compute geographic source influence proportions
# ─────────────────────────────────────────────
echo ""
echo "[STEP 3-1] Computing geographic source proportions for each population..."
"$PYTHON_BIN" "$PYTHON_DIR/3-1-haplogroup_geo_influence.py" \
    --primary-geo-tsv     "$PRIMARY_GEO_TSV" \
    --altaic-excel        "$ALTAIC_EXCEL" \
    --altaic-sheet        "$CFG_RUNTIME_ALTAIC_SHEET" \
    --new-sample-col      "$CFG_RUNTIME_ALTAIC_NEW_SAMPLE_COL" \
    --new-sample-val      "$CFG_RUNTIME_ALTAIC_NEW_SAMPLE_VAL" \
    --output-dir          "$OUTPUT_TABLE_DIR" \
    --min-population-size "$CFG_RUNTIME_MIN_POPULATION_SIZE"
echo "[STEP 3-1] Done."

# ─────────────────────────────────────────────
# Step 3-2: Python preview chart (fast, no R dependency)
# ─────────────────────────────────────────────
echo ""
echo "[STEP 3-2] Drawing Python preview stacked bar chart..."
"$PYTHON_BIN" "$PYTHON_DIR/3-2-visualize_geo_influence.py" \
    --input-dir  "$OUTPUT_TABLE_DIR" \
    --output-dir "$OUTPUT_FIGURE_DIR"
echo "[STEP 3-2] Done."

# ─────────────────────────────────────────────
# Step 3-3: prepare long-format and map wide-format data for R
# ─────────────────────────────────────────────
echo ""
echo "[STEP 3-3] Preparing R visualization input data..."
"$PYTHON_BIN" "$PYTHON_DIR/3-3-prepare_r_data.py" \
    --input-table-dir "$OUTPUT_TABLE_DIR" \
    --province-tsv    "$PROVINCE_TSV" \
    --color-tsv       "$COLOR_TSV" \
    --output-dir      "$OUTPUT_TABLE_DIR"
echo "[STEP 3-3] Done."

# ─────────────────────────────────────────────
# Step 3-4: R publication-quality stacked bar chart
# ─────────────────────────────────────────────
echo ""
echo "[STEP 3-4] Drawing R publication-quality stacked bar chart..."
"$RSCRIPT_BIN" "$SRC_DIR/3-1-barplot_geo_influence.R" \
    "$OUTPUT_TABLE_DIR/barplot_long.tsv" \
    "$OUTPUT_TABLE_DIR/color_clean.tsv" \
    "$OUTPUT_FIGURE_DIR/geo_influence_barplot_R.pdf"
echo "[STEP 3-4] Done."

# ─────────────────────────────────────────────
# Step 3-5: R province-level pie-chart map
# ─────────────────────────────────────────────
echo ""
echo "[STEP 3-5] Drawing R province-level pie-chart map..."
"$RSCRIPT_BIN" "$SRC_DIR/3-2-map_geo_influence.R" \
    "$OUTPUT_TABLE_DIR/map_province_wide.tsv" \
    "$OUTPUT_TABLE_DIR/color_clean.tsv" \
    "$TIF_DEM" \
    "$CFG_RUNTIME_DEM_AGGREGATE_FACT" \
    "$SHP_PROVINCE" \
    "$SHP_DASHLINE" \
    "$CFG_RUNTIME_PIE_SIZE_MIN" \
    "$CFG_RUNTIME_PIE_SIZE_MAX" \
    "$CFG_RUNTIME_CHINA_XMIN" \
    "$CFG_RUNTIME_CHINA_XMAX" \
    "$CFG_RUNTIME_CHINA_YMIN" \
    "$CFG_RUNTIME_CHINA_YMAX" \
    "$OUTPUT_FIGURE_DIR/geo_influence_map_R.pdf"
echo "[STEP 3-5] Done."

echo ""
echo "============================================================"
echo " Step 3 fully complete."
echo "  Table output: $OUTPUT_TABLE_DIR"
echo "  Figure output: $OUTPUT_FIGURE_DIR"
echo "============================================================"
