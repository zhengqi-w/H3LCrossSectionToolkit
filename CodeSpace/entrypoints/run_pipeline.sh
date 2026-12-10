#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TOOLKIT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
PYTHON_CMD="${PYTHON_EXECUTABLE:-python3}"
if ! command -v "$PYTHON_CMD" >/dev/null 2>&1; then
  printf 'Python not found: %s. Set PYTHON_EXECUTABLE or activate your environment.\n' "$PYTHON_CMD" >&2
  exit 127
fi
export H3L_TOOLKIT_ROOT="${H3L_TOOLKIT_ROOT:-$TOOLKIT_DIR}"
exec "$PYTHON_CMD" "$TOOLKIT_DIR/scripts/runtime/h3l.py" "$@"
