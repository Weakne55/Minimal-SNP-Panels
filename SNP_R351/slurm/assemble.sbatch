#!/bin/bash
#SBATCH --partition=main
#SBATCH --qos=normal
#SBATCH --job-name=snp_catalog
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --output=logs/assemble_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?}"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
"${R35_PYTHON:?}" -u -m src.export --project "$PWD/.."
"${R35_PYTHON:?}" -u -m src.report
echo 'READY'
