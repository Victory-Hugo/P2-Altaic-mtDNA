#!/usr/bin/env bash
# Check runtime environment dependencies (Python interpreter + required Python packages)

set -euo pipefail

CONFIG_PATH="${1:-}"
if [[ -z "$CONFIG_PATH" ]]; then
    echo "[ERROR] Usage: bash script/check_env.sh <config_path>" >&2
    exit 1
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$SCRIPT_DIR/load_config.sh" "$CONFIG_PATH"

PYTHON_BIN="$CFG_TOOLS_PYTHON_BIN"

# Check Python interpreter
if [[ ! -x "$PYTHON_BIN" ]]; then
    echo "[ERROR] Python interpreter not found or not executable: $PYTHON_BIN" >&2
    exit 1
fi

# Check required Python packages
REQUIRED_PACKAGES=("pysam" "numpy" "pandas" "yaml")
for pkg in "${REQUIRED_PACKAGES[@]}"; do
    if ! "$PYTHON_BIN" -c "import $pkg" 2>/dev/null; then
        echo "[ERROR] Missing Python package: $pkg (please install it in the configured environment)" >&2
        exit 1
    fi
done

echo "[OK] Environment check passed (Python: $PYTHON_BIN)"
