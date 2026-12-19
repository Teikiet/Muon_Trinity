#!/bin/bash
#SBATCH --account=owner-guest
#SBATCH --partition=kingspeak-guest
#SBATCH --time=00:20:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --job-name=tbr_m5f
#SBATCH --output=/scratch/general/vast/u1520754/log/tbr_m5f_%j.out
#SBATCH --error=/scratch/general/vast/u1520754/log/tbr_m5f_%j.err

set -euo pipefail

BASE_DIR=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
PY=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
RUN_ID=${SLURM_JOB_ID}_${SLURM_STEP_ID:-batch}
SCRATCH_DIR=${SCRATCH:-/scratch/general/vast/u1520754}
export OPENBLAS_NUM_THREADS=1
export NUMBA_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export PYTHONDONTWRITEBYTECODE=1
export NUMBA_CACHE_DIR="$SCRATCH_DIR/tbr/numba_cache"
cd "$BASE_DIR"

echo "host $(hostname) | job $RUN_ID | $(date -Is)"
"$PY" -u scripts/m5f_extinction.py --output "$SCRATCH_DIR/tbr/M5f_extinction_$RUN_ID.npz" "$@"
"$PY" -m pytest -q
