#!/bin/bash
#SBATCH --partition=main
#SBATCH --qos=normal
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/grid_complete_r35/%x_%A_%a.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
P=snp_grid_r351
py="${R35_PYTHON:?}"
case "$1" in
 check) "$py" "$P/pipeline.py" preflight;;
 ready|repair)
  read -r sp split level < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" reports/grid_complete_r35/tasks.tsv)
  test -n "$split"
  if [[ $1 == repair ]];then "$py" "$P/pipeline.py" prepare "$sp" "$split";fi
  "$py" "$P/dispatch.py" "$sp" "$split";;
 pack) "$py" "$P/pack.py";;
 summary)
  species=(polar_bear beluga)
  "$py" "$P/summary.py" "${species[$SLURM_ARRAY_TASK_ID]}";;
 *) exit 2;;
esac
