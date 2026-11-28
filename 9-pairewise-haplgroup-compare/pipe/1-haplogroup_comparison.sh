#!/usr/bin/env bash
# Master control script: Altaic-speaking populations haplogroup pairwise frequency comparison
# Usage: bash pipe/1-haplogroup_comparison.sh [conf/Config.yaml]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(dirname "$SCRIPT_DIR")"
CONFIG_FILE="${1:-$BASE_DIR/conf/Config.yaml}"

echo "======================================================"
echo "  Altaic Haplogroup Pairwise Frequency Comparison Pipeline"
echo "  Config file: $CONFIG_FILE"
echo "======================================================"

# Load configuration
source "$BASE_DIR/script/load_config.sh" "$CONFIG_FILE"

# Build paths from config variables (using absolute paths throughout)
BASE="${PROJECT__BASE_DIR}"
CONDA_BIN="${TOOLS__CONDA_BIN}"
ENV_NAME="${TOOLS__PYTHON_ENV_NAME}"

EXCEL="$BASE/${INPUTS__EXCEL_FILE}"
SHEET="${INPUTS__EXCEL_SHEET}"
NEW_SAMPLE_COL="${INPUTS__NEW_SAMPLE_COL}"
NEW_SAMPLE_VAL="${INPUTS__NEW_SAMPLE_VAL}"
PROVINCE_TSV="$BASE/${INPUTS__PROVINCE_TSV}"

TEMP_DIR="$BASE/${PATHS__TEMP_STEP1}"
OUTPUT_TABLE_DIR="$BASE/${PATHS__OUTPUT_STEP1_TABLE}"

GROUPS_TSV="$TEMP_DIR/groups_data.tsv"
RESULT_TSV="$OUTPUT_TABLE_DIR/haplogroup_comparison.tsv"

PYTHON_STEP1="$BASE/python/1-1-prepare_groups.py"
PYTHON_STEP2="$BASE/python/1-2-frequency_comparison.py"
PYTHON_STEP3="$BASE/python/1-3-top20_by_difference.py"
PYTHON_STEP4="$BASE/python/1-4-clade_frequency_comparison.py"
R_STEP5="$BASE/src/2-1-manhattan_plot.R"

TOP20_TSV="$OUTPUT_TABLE_DIR/haplogroup_comparison_top20.tsv"
TOP_N="${RUNTIME__TOP_N:-20}"

CLADE_TSV="$OUTPUT_TABLE_DIR/haplogroup_comparison_clade.tsv"
CLADE_TOP20_TSV="$OUTPUT_TABLE_DIR/haplogroup_comparison_clade_top20.tsv"

PHYLOTREE_JSON="$BASE/${INPUTS__PHYLOTREE_JSON}"
COLOR_TSV="$BASE/${INPUTS__COLOR_TSV}"
RSCRIPT_BIN="${TOOLS__RSCRIPT_BIN}"
FIGURE_DIR="$BASE/${PATHS__OUTPUT_STEP1_FIGURE}"
FIGURE_DIR_CLADE="$BASE/${PATHS__OUTPUT_STEP1_FIGURE_CLADE}"

# Check dependency files
for f in "$EXCEL" "$PROVINCE_TSV" "$PYTHON_STEP1" "$PYTHON_STEP2" "$PYTHON_STEP3" "$PYTHON_STEP4" "$R_STEP5" "$COLOR_TSV" "$PHYLOTREE_JSON"; do
    if [[ ! -f "$f" ]]; then
        echo "[ERROR] File not found: $f" >&2
        exit 1
    fi
done

# Create output directories
mkdir -p "$TEMP_DIR" "$OUTPUT_TABLE_DIR"

echo ""
echo "------------------------------------------------------"
echo "Step 1: Data loading, filtering, and grouping"
echo "------------------------------------------------------"
"$CONDA_BIN" run -n "$ENV_NAME" python "$PYTHON_STEP1" \
    --excel "$EXCEL" \
    --province-tsv "$PROVINCE_TSV" \
    --output "$GROUPS_TSV" \
    --sheet-name "$SHEET" \
    --new-sample-col "$NEW_SAMPLE_COL" \
    --new-sample-val "$NEW_SAMPLE_VAL"

echo ""
echo "------------------------------------------------------"
echo "Step 2: Haplogroup frequency statistical testing"
echo "------------------------------------------------------"
"$CONDA_BIN" run -n "$ENV_NAME" python "$PYTHON_STEP2" \
    --input "$GROUPS_TSV" \
    --output "$RESULT_TSV"

echo ""
echo "------------------------------------------------------"
echo "Step 3: Selecting Top${TOP_N} haplogroups with largest differences per group"
echo "------------------------------------------------------"
"$CONDA_BIN" run -n "$ENV_NAME" python "$PYTHON_STEP3" \
    --input "$RESULT_TSV" \
    --output "$TOP20_TSV" \
    --top-n "$TOP_N"

echo ""
echo "------------------------------------------------------"
echo "Step 4: Clade-inclusive haplogroup frequency comparison"
echo "------------------------------------------------------"
"$CONDA_BIN" run -n "$ENV_NAME" python "$PYTHON_STEP4" \
    --input     "$GROUPS_TSV" \
    --phylotree "$PHYLOTREE_JSON" \
    --output    "$CLADE_TSV"

echo ""
echo "------------------------------------------------------"
echo "Step 4b: Selecting Top${TOP_N} haplogroups with largest differences (clade-inclusive version)"
echo "------------------------------------------------------"
"$CONDA_BIN" run -n "$ENV_NAME" python "$PYTHON_STEP3" \
    --input  "$CLADE_TSV" \
    --output "$CLADE_TOP20_TSV" \
    --top-n  "$TOP_N"

echo ""
echo "------------------------------------------------------"
echo "Step 5: Plot Manhattan plot (exact version)"
echo "------------------------------------------------------"
mkdir -p "$FIGURE_DIR"
"$RSCRIPT_BIN" "$R_STEP5" \
    "$RESULT_TSV" \
    "$COLOR_TSV" \
    "$FIGURE_DIR"

echo ""
echo "------------------------------------------------------"
echo "Step 6: Plot Manhattan plot (clade-inclusive version)"
echo "------------------------------------------------------"
mkdir -p "$FIGURE_DIR_CLADE"
"$RSCRIPT_BIN" "$R_STEP5" \
    "$CLADE_TSV" \
    "$COLOR_TSV" \
    "$FIGURE_DIR_CLADE"

echo ""
echo "======================================================"
echo "  Pipeline complete!"
echo "  Exact version results:          $RESULT_TSV"
echo "  Clade-inclusive results:        $CLADE_TSV"
echo "  Clade-inclusive Top${TOP_N}:   $CLADE_TOP20_TSV"
echo "  Top${TOP_N} results:           $TOP20_TSV"
echo "  Exact version figures:          $FIGURE_DIR"
echo "  Clade-inclusive figures:        $FIGURE_DIR_CLADE"
echo "======================================================"
