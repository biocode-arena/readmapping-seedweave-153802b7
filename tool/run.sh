#!/usr/bin/env bash
set -euo pipefail
base="$(cd "$(dirname "$0")" && pwd)"
if [[ ! -x "$base/seedweave" ]]; then "$base/build.sh"; fi
exec python3 "$base/stream.py" "$@"
