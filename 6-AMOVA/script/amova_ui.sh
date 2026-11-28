#!/usr/bin/env bash
# ─────────────────────────────────────────────────────────────────────────────
# script/amova_ui.sh  —  AMOVA Pipeline terminal UI utility library
#
# Usage: source script/amova_ui.sh
# All UI functions write to stderr, without affecting the stdout data stream.
# Call amova_ui_init before log redirection (exec 2>&1) to ensure correct terminal color detection.
# ─────────────────────────────────────────────────────────────────────────────

if [[ -n "${_AMOVA_UI_SH_LOADED:-}" ]]; then return 0; fi
_AMOVA_UI_SH_LOADED=1

# ══════════════════════════════════════════════════════════════════════════════
# Terminal capability detection (idempotent, safe to call multiple times)
# ══════════════════════════════════════════════════════════════════════════════

_AMOVA_UI_READY=0

amova_ui_init() {
    [[ "$_AMOVA_UI_READY" -eq 1 ]] && return 0
    _AMOVA_UI_READY=1

    local stderr_tty=0 color_count=0
    local locale="${LC_ALL:-${LC_CTYPE:-${LANG:-}}}"

    [[ -t 2 ]] && stderr_tty=1

    # ── Color support ──────────────────────────────────────────────────────────────
    _UI_COLOR=0
    if [[ -z "${NO_COLOR:-}" && "${TERM:-}" != "dumb" && "$stderr_tty" -eq 1 ]]; then
        if command -v tput >/dev/null 2>&1; then
            color_count=$(tput colors 2>/dev/null || printf '0')
        else
            color_count=8
        fi
        [[ "$color_count" =~ ^[0-9]+$ ]] && (( color_count >= 8 )) && _UI_COLOR=1
    fi

    # ── Unicode support ───────────────────────────────────────────────────────────
    _UI_UNICODE=0
    case "$locale" in *UTF-8*|*utf8*|*utf-8*) _UI_UNICODE=1 ;; esac
    [[ -n "${AMOVA_ASCII_ONLY:-}" ]] && _UI_UNICODE=0

    # ── Color variables (teal / gold / violet color scheme) ─────────────────────────────
    if [[ "$_UI_COLOR" -eq 1 ]]; then
        _C0=$'\033[0m'              # reset
        _CB=$'\033[1m'             # bold
        _CD=$'\033[2m'             # dim
        _CTEAL=$'\033[38;5;38m'    # teal (primary color)
        _CGOLD=$'\033[38;5;214m'   # gold (highlighted values)
        _CGRN=$'\033[38;5;119m'    # light green (OK / within)
        _CAMB=$'\033[38;5;208m'    # amber (warning)
        _CRED=$'\033[38;5;196m'    # red (error)
        _CVIO=$'\033[38;5;141m'    # violet (step number / among groups)
        _CSLV=$'\033[38;5;250m'    # silver grey (secondary text)
    else
        _C0="" _CB="" _CD="" _CTEAL="" _CGOLD=""
        _CGRN="" _CAMB="" _CRED="" _CVIO="" _CSLV=""
    fi

    # ── Icon set ─────────────────────────────────────────────────────────────────
    if [[ "$_UI_UNICODE" -eq 1 ]]; then
        _IC_OK="✓"
        _IC_CACHED="⊙"
        _IC_WARN="△"
        _IC_ERR="✗"
        _IC_INFO="·"
        _IC_STEP="◆"
        _IC_ARROW="→"
        _IC_RULE="╌"
        _IC_BAR_FULL="█"
        _IC_BAR_LITE="░"
        _IC_TEE="├"
        _IC_END="└"
        _IC_VRT="│"
    else
        _IC_OK="+"
        _IC_CACHED="~"
        _IC_WARN="!"
        _IC_ERR="x"
        _IC_INFO="."
        _IC_STEP="#"
        _IC_ARROW="->"
        _IC_RULE="-"
        _IC_BAR_FULL="#"
        _IC_BAR_LITE="."
        _IC_TEE="|"
        _IC_END="'"
        _IC_VRT="|"
    fi
}

# ══════════════════════════════════════════════════════════════════════════════
# Internal utilities
# ══════════════════════════════════════════════════════════════════════════════

_ui_rep() {
    # Repeat character $1 a total of $2 times
    local ch="$1" n="$2" out="" i=0
    while (( i < n )); do out+="$ch"; (( i++ )); done
    printf '%s' "$out"
}

_ui_hr() {
    # Horizontal separator line (default width 68)
    local w="${1:-68}"
    printf '%b%s%b\n' "$_CD" "$(_ui_rep "$_IC_RULE" "$w")" "$_C0" >&2
}

# ══════════════════════════════════════════════════════════════════════════════
# Message levels
# ══════════════════════════════════════════════════════════════════════════════

ui_info() {
    amova_ui_init
    printf '%b%s%b  %s\n' "$_CTEAL" "$_IC_INFO" "$_C0" "$1" >&2
}

ui_ok() {
    amova_ui_init
    printf '%b%s%b  %s\n' "$_CGRN$_CB" "$_IC_OK" "$_C0" "$1" >&2
}

ui_cache_hit() {
    # Step cache hit (skip recomputation)
    amova_ui_init
    local step="$1" title="$2" reason="${3:-fingerprint match}"
    printf '%b%s%b  Step %s cached  %b%s%b  %b%s%b\n' \
        "$_CTEAL$_CB" "$_IC_CACHED" "$_C0" \
        "$step" \
        "$_CSLV" "$title" "$_C0" \
        "$_CD" "$reason" "$_C0" >&2
}

ui_cache_miss() {
    # Cache miss or invalidated
    amova_ui_init
    local reason="${1:-}"
    [[ -n "$reason" ]] && printf '%b%s%b  %s\n' "$_CAMB" "$_IC_INFO" "$_C0" "$reason" >&2
}

ui_warn() {
    amova_ui_init
    printf '%b%s%b  %s\n' "$_CAMB$_CB" "$_IC_WARN" "$_C0" "$1" >&2
}

ui_error() {
    amova_ui_init
    printf '%b%s%b  %s\n' "$_CRED$_CB" "$_IC_ERR" "$_C0" "$1" >&2
}

# ══════════════════════════════════════════════════════════════════════════════
# Step header / completion
# ══════════════════════════════════════════════════════════════════════════════

ui_step_begin() {
    amova_ui_init
    local num="$1" title="$2"
    printf '\n' >&2
    _ui_hr
    printf '%b%s  Step %-2s%b  %b%s%b\n' \
        "$_CVIO$_CB" "$_IC_STEP" "$num" "$_C0" \
        "$_CB" "$title" "$_C0" >&2
    _ui_hr
}

ui_step_done() {
    amova_ui_init
    local num="$1" title="$2" secs="${3:-}"
    local time_hint=""
    [[ -n "$secs" ]] && time_hint="  ${_CD}elapsed ${secs}s${_C0}"
    printf '%b%s%b  Step %s done  %b%s%b%s\n' \
        "$_CGRN$_CB" "$_IC_OK" "$_C0" \
        "$num" \
        "$_CSLV" "$title" "$_C0" \
        "$time_hint" >&2
}

# ══════════════════════════════════════════════════════════════════════════════
# Key-value / statistics output
# ══════════════════════════════════════════════════════════════════════════════

ui_kv() {
    # General key-value pair (configuration parameter display)
    amova_ui_init
    local key="$1" val="$2"
    printf '  %b%-22s%b %b%s%b\n' \
        "$_CSLV" "$key" "$_C0" \
        "$_CB" "$val" "$_C0" >&2
}

ui_stat() {
    # AMOVA statistics result (name + gold highlighted value)
    amova_ui_init
    local label="$1" value="$2"
    printf '  %b%s%b  %-28s%b%s%b\n' \
        "$_CTEAL" "$_IC_ARROW" "$_C0" \
        "$label" \
        "$_CGOLD$_CB" "$value" "$_C0" >&2
}

ui_check() {
    # Environment check entry (pass / fail)
    amova_ui_init
    local item="$1" status="${2:-ok}"
    if [[ "$status" == "ok" ]]; then
        printf '  %b%s%b  %s\n' "$_CGRN$_CB" "$_IC_OK" "$_C0" "$item" >&2
    else
        printf '  %b%s%b  %s\n' "$_CRED$_CB" "$_IC_ERR" "$_C0" "$item" >&2
    fi
}

# ══════════════════════════════════════════════════════════════════════════════
# Banner / Logo
# ══════════════════════════════════════════════════════════════════════════════

ui_logo() {
    # Variance component bar chart: Va / Vb / Vc three layers, lengths reflect typical AMOVA weight relationships
    amova_ui_init
    if [[ "$_UI_UNICODE" -eq 1 ]]; then
        printf '  %b%-18s%b %b%s%b%s\n' \
            "$_CSLV" "Va  among groups" "$_C0" \
            "$_CVIO$_CB" "$(_ui_rep "$_IC_BAR_FULL" 5)" "$_C0" \
            "${_CD}$(_ui_rep "$_IC_BAR_LITE" 19)${_C0}" >&2
        printf '  %b%-18s%b %b%s%b%s\n' \
            "$_CSLV" "Vb  among pops" "$_C0" \
            "$_CTEAL$_CB" "$(_ui_rep "$_IC_BAR_FULL" 10)" "$_C0" \
            "${_CD}$(_ui_rep "$_IC_BAR_LITE" 14)${_C0}" >&2
        printf '  %b%-18s%b %b%s%b%s\n' \
            "$_CSLV" "Vc  within pops" "$_C0" \
            "$_CGRN$_CB" "$(_ui_rep "$_IC_BAR_FULL" 24)" "$_C0" \
            "" >&2
        printf '  %b%s%b\n' "$_CD" \
            "$(_ui_rep ' ' 20)└── FST = (Va+Vb) / (Va+Vb+Vc)" "$_C0" >&2
    else
        printf '  %-18s %s\n' "Va  among groups"  "##### ..................." >&2
        printf '  %-18s %s\n' "Vb  among pops"    "########## .............." >&2
        printf '  %-18s %s\n' "Vc  within pops"   "########################" >&2
        printf '  %s\n' "                    FST = (Va+Vb)/(Va+Vb+Vc)" >&2
    fi
}

ui_banner() {
    # Startup banner: logo + title + version info
    amova_ui_init
    printf '\n' >&2
    _ui_hr
    ui_logo
    printf '\n' >&2
    printf '  %bAMOVA Pipeline%b\n' "$_CB" "$_C0" >&2
    printf '  %bAnalysis of Molecular Variance%b\n' "$_CTEAL" "$_C0" >&2
    printf '  %bExcoffier et al. (1992) Genetics 131:479-491%b\n' "$_CD" "$_C0" >&2
    _ui_hr
    printf '\n' >&2
}

ui_final_summary() {
    # Summary box displayed at pipeline completion
    amova_ui_init
    printf '\n' >&2
    _ui_hr
    printf '  %b%s%b  %bPipeline complete%b\n' \
        "$_CGRN$_CB" "$_IC_OK" "$_C0" "$_CB" "$_C0" >&2
    _ui_hr
}
