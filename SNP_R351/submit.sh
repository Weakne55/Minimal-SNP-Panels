#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export R35_PYTHON="${R35_PYTHON:-$(dirname "$PWD")/.snp_grid_r34_env/bin/python}"
export PYTHONDONTWRITEBYTECODE=1
[[ -x "$R35_PYTHON" ]] || { echo "Не найден Python R3.4: $R35_PYTHON" >&2; exit 1; }
if [[ -f results/COMPLETE && -s reports/SNP_Atlas_R35.html ]];then
 "$R35_PYTHON" -m src.export --verify
 head -1 results/SOURCE.txt
 exit 0
fi
test -s ../reports/grid_complete_r35/tasks.tsv || { echo 'Распакуйте папку в корне проекта R3.5.1' >&2; exit 1; }
for s in beluga polar_bear;do
 for f in "../results/$s/03_cv_splits/cv_splits.tsv" "../results/$s/08_validation/grid_reuse_r34/r01_o01_i00/rank/rankings.npz" "../results/$s/08_validation/grid_complete_r35/r01_o01_i00/grid/predictions.npz" "../reports/grid_complete_r35/$s/coverage.json";do
  [[ -s "$f" ]] || { echo "Отсутствует $f" >&2;exit 1; }
 done
done
mkdir -p logs reports
"$R35_PYTHON" -c 'from src.config import grid_keys; print("Конфигураций на одно разбиение",len(grid_keys()))'
job=$(sbatch --parsable --export=ALL slurm/assemble.sbatch)
printf "Задание %s\nЛог %s/logs/assemble_%s.log\n" "$job" "$PWD" "${job%%;*}"
