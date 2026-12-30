#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
"${R35_PYTHON:-$PWD/.snp_grid_r34_env/bin/python}" snp_grid_r351/status.py
if command -v squeue >/dev/null; then
 squeue -h -u "$(id -un)" -o '%j %i %T %M %R' | awk '$1 ~ /^gr35(1)?_/'
fi
