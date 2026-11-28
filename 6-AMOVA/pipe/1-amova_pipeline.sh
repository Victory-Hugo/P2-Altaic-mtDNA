#!/usr/bin/env bash
# =============================================================================
# AMOVA Pipeline — Master control script
# Usage: bash pipe/1-amova_pipeline.sh [config_path]
# Default config_path = <project root>/conf/Config.yaml
#
# Checkpoint-resume mechanism
# ─────────────────────────────────────────────────────────────────────────────
# Step 1 (VCF parsing): computes input fingerprint (VCF size+timestamp, grouping file MD5, parameter string).
#   If the fingerprint matches the previous run and all output files are intact, this step is skipped in < 1s.
#
# Step 2 (AMOVA computation): each scenario independently maintains a cache key (scenario definition + permutation parameters).
#   overwrite=false: if fingerprint matches, skip the scenario;
#   overwrite=true:  always recompute, but also refresh the cache key.
#
# To force a full rerun, set overwrite: true and delete all .amova_cache files,
# or simply run: rm -rf output/ temp/
# =============================================================================
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
CONFIG_PATH="${1:-$PROJECT_ROOT/conf/Config.yaml}"

# ── UI library (sourced and initialized before log redirection to ensure correct terminal detection) ─────────────────
source "$PROJECT_ROOT/script/amova_ui.sh"
amova_ui_init

# ── Configuration file check ──────────────────────────────────────────────────────────────
if [[ ! -f "$CONFIG_PATH" ]]; then
    ui_error "Configuration file not found: $CONFIG_PATH"
    exit 1
fi

ui_banner

# ── Load configuration ──────────────────────────────────────────────────────────────────
ui_info "Loading configuration: $CONFIG_PATH"
source "$PROJECT_ROOT/script/load_config.sh" "$CONFIG_PATH"

for var in CFG_PROJECT_BASE_DIR CFG_PROJECT_INPUT_VCF CFG_PROJECT_INPUT_SCENARIOS \
           CFG_PROJECT_CONTIG_NAME CFG_TOOLS_PYTHON_BIN \
           CFG_PATHS_PYTHON_DIR CFG_PATHS_LOG_DIR \
           CFG_PATHS_OUTPUT_STEP1_TABLE CFG_PATHS_TEMP_STEP1 \
           CFG_PATHS_OUTPUT_STEP2_TABLE CFG_PATHS_OUTPUT_STEP2_REPORT \
           CFG_RUNTIME_MIN_POP_SIZE CFG_RUNTIME_PERMUTATION_N \
           CFG_RUNTIME_RANDOM_SEED CFG_RUNTIME_OVERWRITE; do
    if [[ -z "${!var:-}" ]]; then
        ui_error "Configuration missing required variable: $var"
        exit 1
    fi
done

# ── Path resolution ──────────────────────────────────────────────────────────────────
resolve_path() {
    local raw="$1"
    if [[ "$raw" = /* ]]; then printf '%s\n' "$raw"
    else printf '%s\n' "$PROJECT_ROOT/$raw"; fi
}

BASE_DIR=$(resolve_path "$CFG_PROJECT_BASE_DIR")
INPUT_VCF=$(resolve_path "$CFG_PROJECT_INPUT_VCF")
SCENARIOS_YAML=$(resolve_path "$CFG_PROJECT_INPUT_SCENARIOS")
CONTIG_NAME="$CFG_PROJECT_CONTIG_NAME"
PYTHON_BIN=$(resolve_path "$CFG_TOOLS_PYTHON_BIN")
PYTHON_DIR=$(resolve_path "$CFG_PATHS_PYTHON_DIR")

LOG_DIR=$(resolve_path "$CFG_PATHS_LOG_DIR")
STEP1_TABLE=$(resolve_path "$CFG_PATHS_OUTPUT_STEP1_TABLE")
STEP1_TEMP=$(resolve_path "$CFG_PATHS_TEMP_STEP1")
STEP2_TABLE=$(resolve_path "$CFG_PATHS_OUTPUT_STEP2_TABLE")
STEP2_REPORT=$(resolve_path "$CFG_PATHS_OUTPUT_STEP2_REPORT")

MIN_POP_SIZE="$CFG_RUNTIME_MIN_POP_SIZE"
PERM_N="$CFG_RUNTIME_PERMUTATION_N"
RAND_SEED="$CFG_RUNTIME_RANDOM_SEED"
OVERWRITE="$CFG_RUNTIME_OVERWRITE"
N_JOBS="${CFG_RUNTIME_N_JOBS:-1}"

REF_GROUP_FILE=$(resolve_path "input/group_master.tsv")

# ── Configuration summary ──────────────────────────────────────────────────────────────────
ui_kv "Input VCF"      "$(basename "$INPUT_VCF")"
ui_kv "Scenarios"      "$(basename "$SCENARIOS_YAML")"
ui_kv "Contig"         "$CONTIG_NAME"
ui_kv "Min pop size"   "$MIN_POP_SIZE"
ui_kv "Permutations"   "$PERM_N"
ui_kv "Random seed"    "$RAND_SEED"
ui_kv "Parallel jobs"  "$N_JOBS"
ui_kv "Overwrite"      "$OVERWRITE"

# ── Create output directories ──────────────────────────────────────────────────────────────
mkdir -p "$LOG_DIR" "$STEP1_TABLE" "$STEP1_TEMP" "$STEP2_TABLE" "$STEP2_REPORT"

# ── Log redirection ────────────────────────────────────────────────────────────────
LOG_FILE="$LOG_DIR/pipeline_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG_FILE") 2>&1
ui_info "Log: $LOG_FILE"

# ── Environment check ──────────────────────────────────────────────────────────────────
bash "$PROJECT_ROOT/script/check_env.sh" "$CONFIG_PATH"

T_PIPELINE=$SECONDS

# ══════════════════════════════════════════════════════════════════════════════
# Cache fingerprint utility functions
# ══════════════════════════════════════════════════════════════════════════════

# Returns file "size_mtime", without reading file contents (very fast for large VCFs)
_file_stat() {
    stat -c "%s_%Y" "$1" 2>/dev/null \
        || stat -f "%z_%m" "$1" 2>/dev/null \
        || printf 'nohash'
}

# Computes MD5 of a string (used to concatenate multiple fields into a unique fingerprint)
_md5_str() {
    printf '%s' "$1" | md5sum | cut -d' ' -f1
}

# ══════════════════════════════════════════════════════════════════════════════
# Step 1  VCF parsing → frequency matrix + genotype matrix
# ══════════════════════════════════════════════════════════════════════════════

# Fingerprint components: VCF size+timestamp | grouping file MD5 | contig name | min population threshold
# Any change in any component will trigger re-parsing
_vcf_stat=$(_file_stat "$INPUT_VCF")
_grp_md5=$(md5sum "$REF_GROUP_FILE" | cut -d' ' -f1)
STEP1_KEY=$(_md5_str "${_vcf_stat}|${_grp_md5}|${CONTIG_NAME}|${MIN_POP_SIZE}")

STEP1_CACHE_FILE="$STEP1_TABLE/.amova_cache"

_step1_outputs_exist() {
    [[ -f "$STEP1_TABLE/allele_freq_matrix.npz" ]] && \
    [[ -f "$STEP1_TABLE/pop_names.txt"          ]] && \
    [[ -f "$STEP1_TABLE/sample_group_map.tsv"   ]] && \
    [[ -f "$STEP1_TABLE/vcf_parse_summary.tsv"  ]]
}

_step1_cache_valid() {
    [[ "$OVERWRITE" != "true" ]] && \
    [[ -f "$STEP1_CACHE_FILE" ]] && \
    [[ "$(cat "$STEP1_CACHE_FILE" 2>/dev/null)" == "$STEP1_KEY" ]] && \
    _step1_outputs_exist
}

if _step1_cache_valid; then
    ui_cache_hit 1 "VCF parsing" "Input unchanged, skipping re-parsing"
else
    if [[ "$OVERWRITE" == "true" ]]; then
        ui_cache_miss "overwrite=true, forcing re-parsing"
    elif ! _step1_outputs_exist; then
        ui_cache_miss "Output files missing, re-parsing"
    else
        ui_cache_miss "Input changed, cache invalidated, re-parsing"
    fi

    ui_step_begin 1 "VCF parsing"
    T1=$SECONDS

    "$PYTHON_BIN" "$PYTHON_DIR/1-1-parse_vcf.py" \
        --vcf                 "$INPUT_VCF" \
        --group-file          "$REF_GROUP_FILE" \
        --id-col              "ID" \
        --pop-col             "Population_Province" \
        --contig-name         "$CONTIG_NAME" \
        --min-pop-size        "$MIN_POP_SIZE" \
        --output-freq-matrix  "$STEP1_TABLE/allele_freq_matrix.npz" \
        --output-pop-names    "$STEP1_TABLE/pop_names.txt" \
        --output-sample-map   "$STEP1_TABLE/sample_group_map.tsv" \
        --output-summary      "$STEP1_TABLE/vcf_parse_summary.tsv"

    # Write cache key (only after successful parsing)
    printf '%s' "$STEP1_KEY" > "$STEP1_CACHE_FILE"
    ui_step_done 1 "VCF parsing" $(( SECONDS - T1 ))
fi

# ══════════════════════════════════════════════════════════════════════════════
# Step 2  AMOVA computation (all scenarios; per-scenario caching handled by Python)
# ══════════════════════════════════════════════════════════════════════════════
ui_step_begin 2 "AMOVA computation"
T2=$SECONDS

"$PYTHON_BIN" "$PYTHON_DIR/1-3-run_amova.py" \
    --freq-matrix    "$STEP1_TABLE/allele_freq_matrix.npz" \
    --pop-names      "$STEP1_TABLE/pop_names.txt" \
    --scenarios      "$SCENARIOS_YAML" \
    --base-dir       "$BASE_DIR" \
    --output-dir     "$STEP2_TABLE" \
    --permutation-n  "$PERM_N" \
    --random-seed    "$RAND_SEED" \
    --overwrite      "$([ "$OVERWRITE" = "true" ] && echo 1 || echo 0)" \
    --n-jobs         "$N_JOBS" \
    --step1-key      "$STEP1_KEY"

ui_step_done 2 "AMOVA computation" $(( SECONDS - T2 ))

# ══════════════════════════════════════════════════════════════════════════════
# Step 3  Summarize results → Markdown report
# ══════════════════════════════════════════════════════════════════════════════
ui_step_begin 3 "Generate report"
T3=$SECONDS

"$PYTHON_BIN" "$PYTHON_DIR/1-4-collect_results.py" \
    --results-dir   "$STEP2_TABLE" \
    --scenarios     "$SCENARIOS_YAML" \
    --output-md     "$STEP2_REPORT/amova_summary.md"

ui_step_done 3 "Generate report" $(( SECONDS - T3 ))

# ══════════════════════════════════════════════════════════════════════════════
# Completion summary
# ══════════════════════════════════════════════════════════════════════════════
ui_final_summary
ui_stat "Report"        "$STEP2_REPORT/amova_summary.md"
ui_stat "Log"           "$LOG_FILE"
ui_stat "Total elapsed" "$(( SECONDS - T_PIPELINE ))s"
printf '\n' >&2
