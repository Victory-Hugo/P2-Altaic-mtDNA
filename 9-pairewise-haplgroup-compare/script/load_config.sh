#!/usr/bin/env bash
# Load Config.yaml as shell variables (supports only two-level section->key: value simple YAML)
# Usage: source script/load_config.sh conf/Config.yaml

set -euo pipefail

CONFIG_FILE="${1:-conf/Config.yaml}"

if [[ ! -f "$CONFIG_FILE" ]]; then
    echo "[ERROR] Config file not found: $CONFIG_FILE" >&2
    exit 1
fi

current_section=""

while IFS= read -r raw_line; do
    # Strip leading and trailing whitespace
    line="${raw_line#"${raw_line%%[! ]*}"}"   # ltrim
    line="${line%"${line##*[! ]}"}"            # rtrim

    # Skip blank lines and pure comment lines
    [[ -z "$line" || "$line" == \#* ]] && continue

    # Detect section header (top-level key, no indentation, ending with colon+space or just colon)
    if [[ "$raw_line" =~ ^([a-zA-Z_][a-zA-Z0-9_]*):[[:space:]]*$ ]]; then
        current_section="${BASH_REMATCH[1]}"
        continue
    fi

    # Detect second-level key-value (lines with leading whitespace)
    if [[ "$raw_line" =~ ^[[:space:]]+([a-zA-Z_][a-zA-Z0-9_]*):[[:space:]]*(.*) ]]; then
        key="${BASH_REMATCH[1]}"
        value="${BASH_REMATCH[2]}"

        # 1. Strip inline comments (find first occurrence of ' #' and truncate)
        if [[ "$value" == *" #"* ]]; then
            before_comment="${value%% #*}"
            value="$before_comment"
        fi

        # 2. Trim leading and trailing whitespace (using read for POSIX trim)
        read -r value <<< "$value" 2>/dev/null || true

        # 3. Strip surrounding quotes
        value="${value#\"}"
        value="${value%\"}"
        value="${value#\'}"
        value="${value%\'}"

        # 4. Export variable: SECTION__KEY=value
        if [[ -n "$current_section" ]]; then
            varname="${current_section^^}__${key^^}"
            export "$varname"="$value"
        fi
    fi
done < "$CONFIG_FILE"

echo "[INFO] Configuration loaded: $CONFIG_FILE"
