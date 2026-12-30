#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
py="${R35_PYTHON:-$(dirname "$PWD")/.snp_grid_r34_env/bin/python}"
if [[ ! -x "$py" ]];then py=python3;fi
export PYTHONDONTWRITEBYTECODE=1
case "${1:-}" in
 check) "$py" -m src.export --verify;;
 ranking) shift; "$py" -m src.ranking.table "$@";;
 example) "$py" -m src.inspect_result beluga r01_o01_i00 js_hwe global05 hwe_shrink 40;;
 *) "$py" -m src.inspect_result "$@";;
esac
