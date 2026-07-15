#!/usr/bin/env bash
# Backward-compatible entrypoint; the supported installer is setup.sh.
set -Eeuo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
printf '[INFO] setup_env.sh is retained for compatibility; using setup.sh.\n'
exec bash "$ROOT_DIR/setup.sh" "$@"
