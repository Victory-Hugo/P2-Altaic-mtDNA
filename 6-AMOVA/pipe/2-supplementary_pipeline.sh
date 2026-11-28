#!/usr/bin/env bash
# =============================================================================
# Reviewer supplementary analysis pipeline
# Usage: bash pipe/2-supplementary_pipeline.sh [config_path]
#
# Functions:
#   1. Generate group_master_extended.tsv (adds latitude/eco-region grouping columns)
#   2. Run supplementary scenario AMOVA (conf/scenarios_supplementary.yaml)
#   3. Compute bootstrap confidence intervals (manchu_yangtze and other scenarios)
#   4. Generate summary report
#
# Output directory: output/3-reviewer-supplementary/
# =============================================================================
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="${1:-$PROJECT_ROOT/conf/Config.yaml}"

source "$PROJECT_ROOT/script/amova_ui.sh"
amova_ui_init

if [[ ! -f "$CONFIG_PATH" ]]; then
    ui_error "Configuration file not found: $CONFIG_PATH"
    exit 1
fi

# ── Load configuration ──────────────────────────────────────────────────────────────────
ui_info "Loading configuration: $CONFIG_PATH"
source "$PROJECT_ROOT/script/load_config.sh" "$CONFIG_PATH"

PYTHON_BIN=$(cd "$SCRIPT_DIR/.." && \
    if [[ "$CFG_TOOLS_PYTHON_BIN" = /* ]]; then echo "$CFG_TOOLS_PYTHON_BIN"
    else echo "$PROJECT_ROOT/$CFG_TOOLS_PYTHON_BIN"; fi)

PYTHON_DIR=$(cd "$SCRIPT_DIR/.." && \
    if [[ "$CFG_PATHS_PYTHON_DIR" = /* ]]; then echo "$CFG_PATHS_PYTHON_DIR"
    else echo "$PROJECT_ROOT/$CFG_PATHS_PYTHON_DIR"; fi)

STEP1_TABLE=$(cd "$SCRIPT_DIR/.." && \
    if [[ "$CFG_PATHS_OUTPUT_STEP1_TABLE" = /* ]]; then echo "$CFG_PATHS_OUTPUT_STEP1_TABLE"
    else echo "$PROJECT_ROOT/$CFG_PATHS_OUTPUT_STEP1_TABLE"; fi)

BASE_DIR="$PROJECT_ROOT"
SUPP_OUTPUT="$PROJECT_ROOT/output/3-reviewer-supplementary"
SUPP_AMOVA_DIR="$SUPP_OUTPUT/1-amova"
SUPP_BOOT_DIR="$SUPP_OUTPUT/2-bootstrap"
SUPP_REPORT_DIR="$SUPP_OUTPUT/3-report"
SUPP_SCENARIOS="$PROJECT_ROOT/conf/scenarios_supplementary.yaml"
ORIG_AMOVA_DIR="$PROJECT_ROOT/output/2-amova/1-table"

N_JOBS="${CFG_RUNTIME_N_JOBS:-4}"
RAND_SEED="${CFG_RUNTIME_RANDOM_SEED:-42}"
PERM_N="${CFG_RUNTIME_PERMUTATION_N:-1000}"

mkdir -p "$SUPP_AMOVA_DIR" "$SUPP_BOOT_DIR" "$SUPP_REPORT_DIR"

ui_kv "Project root"  "$PROJECT_ROOT"
ui_kv "Python"        "$PYTHON_BIN"
ui_kv "Permutations"  "$PERM_N"
ui_kv "Parallel jobs" "$N_JOBS"

T_PIPELINE=$SECONDS
LOG_DIR=$(cd "$SCRIPT_DIR/.." && \
    if [[ "$CFG_PATHS_LOG_DIR" = /* ]]; then echo "$CFG_PATHS_LOG_DIR"
    else echo "$PROJECT_ROOT/$CFG_PATHS_LOG_DIR"; fi)
mkdir -p "$LOG_DIR"
LOG_FILE="$LOG_DIR/supplementary_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG_FILE") 2>&1
ui_info "Log: $LOG_FILE"

# ══════════════════════════════════════════════════════════════════════════════
# Step 1  Generate extended grouping file
# ══════════════════════════════════════════════════════════════════════════════
ui_step_begin 1 "Generate extended grouping file"
T1=$SECONDS

"$PYTHON_BIN" "$PYTHON_DIR/2-1-add_geo_groups.py" \
    --input  "$PROJECT_ROOT/input/group_master.tsv" \
    --output "$PROJECT_ROOT/input/group_master_extended.tsv"

ui_step_done 1 "Generate extended grouping file" $(( SECONDS - T1 ))

# ══════════════════════════════════════════════════════════════════════════════
# Step 2  Supplementary scenario AMOVA
# ══════════════════════════════════════════════════════════════════════════════
ui_step_begin 2 "Supplementary scenario AMOVA"
T2=$SECONDS

"$PYTHON_BIN" "$PYTHON_DIR/1-3-run_amova.py" \
    --freq-matrix    "$STEP1_TABLE/allele_freq_matrix.npz" \
    --pop-names      "$STEP1_TABLE/pop_names.txt" \
    --scenarios      "$SUPP_SCENARIOS" \
    --base-dir       "$BASE_DIR" \
    --output-dir     "$SUPP_AMOVA_DIR" \
    --permutation-n  "$PERM_N" \
    --random-seed    "$RAND_SEED" \
    --overwrite      1 \
    --n-jobs         "$N_JOBS"

ui_step_done 2 "Supplementary scenario AMOVA" $(( SECONDS - T2 ))

# ══════════════════════════════════════════════════════════════════════════════
# Step 3  Bootstrap confidence intervals
# ══════════════════════════════════════════════════════════════════════════════
ui_step_begin 3 "Bootstrap confidence intervals"
T3=$SECONDS

"$PYTHON_BIN" "$PYTHON_DIR/2-2-bootstrap_ci.py" \
    --freq-matrix      "$STEP1_TABLE/allele_freq_matrix.npz" \
    --pop-names        "$STEP1_TABLE/pop_names.txt" \
    --orig-amova-dir   "$ORIG_AMOVA_DIR" \
    --supp-amova-dir   "$SUPP_AMOVA_DIR" \
    --group-file       "$PROJECT_ROOT/input/group_master_extended.tsv" \
    --orig-scenarios   "$PROJECT_ROOT/conf/scenarios.yaml" \
    --supp-scenarios   "$SUPP_SCENARIOS" \
    --n-bootstrap      1000 \
    --random-seed      "$RAND_SEED" \
    --n-jobs           "$N_JOBS" \
    --output-dir       "$SUPP_BOOT_DIR"

ui_step_done 3 "Bootstrap confidence intervals" $(( SECONDS - T3 ))

# ══════════════════════════════════════════════════════════════════════════════
# Step 4  Generate summary report
# ══════════════════════════════════════════════════════════════════════════════
ui_step_begin 4 "Generate summary report"
T4=$SECONDS

"$PYTHON_BIN" "$PYTHON_DIR/2-3-collect_reviewer_report.py" \
    --orig-amova-dir   "$ORIG_AMOVA_DIR" \
    --supp-amova-dir   "$SUPP_AMOVA_DIR" \
    --bootstrap-dir    "$SUPP_BOOT_DIR" \
    --orig-scenarios   "$PROJECT_ROOT/conf/scenarios.yaml" \
    --supp-scenarios   "$SUPP_SCENARIOS" \
    --output-md        "$SUPP_REPORT_DIR/reviewer_supplement.md"

ui_step_done 4 "Generate summary report" $(( SECONDS - T4 ))

# ══════════════════════════════════════════════════════════════════════════════
ui_final_summary
ui_stat "Report"        "$SUPP_REPORT_DIR/reviewer_supplement.md"
ui_stat "Log"           "$LOG_FILE"
ui_stat "Total elapsed" "$(( SECONDS - T_PIPELINE ))s"
printf '\n' >&2
