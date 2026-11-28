#!/usr/bin/env bash
# ============================================================
# Geospatial Interpolation Pipeline Main Control Script
#
# Usage:
#   bash pipe/interpolate_map.sh [config_file]
#
# Arguments:
#   config_file  Path to config file (optional; default: <project_root>/conf/config.yaml)
#
# Output:
#   output/batch-interpolation.pdf
#   log/interpolate_<timestamp>.log
# ============================================================

set -euo pipefail

PIPE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASEDIR="$(dirname "${PIPE_DIR}")"

# shellcheck source=pipe/console_ui.sh
source "${PIPE_DIR}/console_ui.sh"
ui_init
ui_logo

CONFIG="${1:-${BASEDIR}/conf/config.yaml}"
RSCRIPT="/usr/bin/Rscript"
LOG_DIR="${BASEDIR}/log"
TMP_DIR="${BASEDIR}/tmp"
TIMESTAMP="$(date '+%Y%m%d_%H%M%S')"
LOG_FILE="${LOG_DIR}/interpolate_${TIMESTAMP}.log"

# ---- Pre-flight checks ----
if [ ! -x "${RSCRIPT}" ]; then
    ui_error "Rscript not found or not executable: ${RSCRIPT}"
    exit 1
fi

if [ ! -f "${CONFIG}" ]; then
    ui_error "Config file not found: ${CONFIG}"
    exit 1
fi

mkdir -p "${LOG_DIR}" "${TMP_DIR}"

# ---- Print startup info ----
ui_section "Geospatial Interpolation Pipeline" "Starting"
ui_kv "Config file" "${CONFIG}"
ui_kv "Log file" "${LOG_FILE}"
ui_kv "Cache directory" "${TMP_DIR}"
ui_kv "Start time" "$(date '+%Y-%m-%d %H:%M:%S')"

# ---- Extract run parameter summary from YAML (requires python3 + PyYAML) ----
_print_config_summary() {
    python3 - "$1" <<'PYEOF'
import sys, os
try:
    import yaml
except ImportError:
    sys.exit(0)
try:
    cfg = yaml.safe_load(open(sys.argv[1], encoding='utf-8'))
    inp    = cfg.get('input', {})
    interp = cfg.get('interpolation', {})
    out    = cfg.get('output', {})
    bg     = cfg.get('background', {})

    list_file = inp.get('list_file', '')
    n_files = '?'
    if list_file:
        if not list_file.startswith('/'):
            base = os.path.dirname(os.path.dirname(os.path.abspath(sys.argv[1])))
            list_file = os.path.join(base, list_file)
        if os.path.exists(list_file):
            lines = [l.strip() for l in open(list_file, encoding='utf-8') if l.strip()]
            n_files = str(len(lines))

    method = interp.get('method', 'both')
    width  = out.get('width',  10)
    height = out.get('height', 7)
    dpi    = out.get('dpi',    300)
    tif_on = bg.get('enabled', False)
    tif_f  = bg.get('tif_file', '')

    print(f"Input files|{n_files} file(s)")
    print(f"Method|{method}")
    print(f"Output size|{width} x {height} inches  @  {dpi} DPI")
    tif_label = ('Enabled  ' + os.path.basename(str(tif_f))) if tif_on else 'Disabled'
    print(f"TIF basemap|{tif_label}")
except Exception:
    pass
PYEOF
}

if command -v python3 >/dev/null 2>&1; then
    while IFS='|' read -r k v; do
        [ -n "${k}" ] && ui_kv "${k}" "${v}"
    done < <(_print_config_summary "${CONFIG}" 2>/dev/null || true)
fi

ui_rule

# ---- Run R Pipeline ----
ui_stage_start "RUN" "Running R interpolation pipeline"

START_TS=$(date +%s)
set +e
"${RSCRIPT}" --vanilla "${PIPE_DIR}/interpolate_map.R" "${CONFIG}" \
    2>&1 \
    | tee -a "${LOG_FILE}" \
    | awk -v c="${UI_USE_COLOR:-0}" '
        c=="1" && /\[Step/            { print "\033[36m" $0 "\033[0m"; next }
        c=="1" && /cache hit/         { print "\033[32m" $0 "\033[0m"; next }
        c=="1" && /cached to disk/    { print "\033[33m" $0 "\033[0m"; next }
        c=="1" && /[Ee]rror/         { print "\033[31m" $0 "\033[0m"; next }
        c=="1" && /[Ww]arn/          { print "\033[33m" $0 "\033[0m"; next }
        { print }
      '
EXIT_CODE=${PIPESTATUS[0]}
END_TS=$(date +%s)
set -e

ELAPSED=$(( END_TS - START_TS ))

ui_stage_end "RUN" "R pipeline completed"

# ---- Print completion info ----
ui_rule
ui_kv "End time" "$(date '+%Y-%m-%d %H:%M:%S')"
ui_kv "Elapsed"  "$(( ELAPSED / 60 ))m $(( ELAPSED % 60 ))s"
ui_kv "Log file" "${LOG_FILE}"

if [ "${EXIT_CODE}" -eq 0 ]; then
    OUT_PDF=$(find "${BASEDIR}/output" -maxdepth 1 -name "*.pdf" -newer "${LOG_FILE}" 2>/dev/null | head -1)
    if [ -z "${OUT_PDF}" ]; then
        OUT_PDF="${BASEDIR}/output/batch-interpolation.pdf"
    fi
    if [ -f "${OUT_PDF}" ]; then
        OUT_SIZE=$(du -sh "${OUT_PDF}" 2>/dev/null | cut -f1 || echo "?")
        ui_kv "Output file" "${OUT_PDF}  (${OUT_SIZE})"
    fi
    ui_ok "Pipeline completed successfully! Output directory: ${BASEDIR}/output"
else
    ui_error "Pipeline failed with exit code: ${EXIT_CODE}  See log: ${LOG_FILE}"
fi

exit "${EXIT_CODE}"
