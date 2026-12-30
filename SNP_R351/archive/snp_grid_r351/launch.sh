#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
P=snp_grid_r351
D=reports/grid_complete_r35
W="$P/worker.sbatch"
export R35_PYTHON="${R35_PYTHON:-$PWD/.snp_grid_r34_env/bin/python}"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PREP="${PREP:-8}"; FIT="${FIT:-24}"
for n in "$PREP" "$FIT"; do [[ "$n" =~ ^[1-9][0-9]*$ ]] || exit 2; done
test -x "$R35_PYTHON" || { echo "Missing R34 Python: $R35_PYTHON" >&2; exit 1; }
case "${1:---resume}" in --resume|--plan) ;; *) echo 'Usage: launch.sh [--plan|--resume]'; exit 2;; esac
test -s "$D/tasks.tsv"
mkdir -p logs/grid_complete_r35
exec 9>"$D/launch.lock"; flock -n 9 || { echo 'Another launcher active';exit 1; }
plan=$("$R35_PYTHON" "$P/plan.py")
mapfile -t indices <<< "$plan"
[[ ${#indices[@]} -eq 2 ]]
if [[ ${1:-} == --plan ]];then exit 0;fi
active=$(squeue -h -u "$(id -un)" -o '%j|%Z')
if awk -F'|' -v wd="$PWD" '$1~/^gr35(1)?_/ && $2==wd {seen=1}END{exit !seen}' <<< "$active";then
 echo 'R3.5 jobs still active. No duplicate submission.';exit 1
fi
submit(){
 local name="$1" deps="$2" answer;shift 2
 local args=()
 if [[ -n "$deps" ]];then args=(--dependency="afterok:$deps" --kill-on-invalid-dep=yes);fi
 answer=$(sbatch --parsable --export=ALL --job-name="gr351_$name" "${args[@]}" "$@" "$W" "$name")
 job="${answer%%;*}"; [[ "$job" =~ ^[0-9]+$ ]] || { echo "$answer";exit 1; }
 printf '%s\t%s\t%s\t%s\n' "$name" "$job" "${deps:-none}" "$(date -Is)" | tee -a "$D/jobs_351.tsv"
}
submit check '' --mem=6G
check=$job
deps=()
if [[ ${indices[0]} != - ]];then
 submit ready "$check" --mem="${FIT_MEM:-10G}" --array="${indices[0]}%$FIT"
 deps+=("$job")
fi
if [[ ${indices[1]} != - ]];then
 submit repair "$check" --mem="${PREP_MEM:-20G}" --array="${indices[1]}%$PREP"
 deps+=("$job")
fi
if [[ ${#deps[@]} -eq 0 ]];then deps+=("$check");fi
both=$(IFS=:; echo "${deps[*]}")
submit summary "$both" --mem=12G --array=0-1
submit pack "$job" --mem=2G
