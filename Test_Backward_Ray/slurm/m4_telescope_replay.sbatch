#!/bin/bash
#SBATCH --job-name=tbr_m4_telescope
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --time=00:25:00
#SBATCH --mem=12G
#SBATCH --cpus-per-task=8
#SBATCH --output=/scratch/general/vast/u1520754/log/tbr_m4_telescope_%j.out

set -euo pipefail
CHPC_HOME=/uufs/chpc.utah.edu/common/home/u1520754
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export NUMBA_CACHE_DIR="${SCRATCH:-/scratch/general/vast/u1520754}/tbr/numba_cache"
cd "$CHPC_HOME/Muon_Trinity/Test_Backward_Ray"
echo "host $(hostname) | $(date -Is)"
"$CHPC_HOME/miniconda3/bin/python" -u scripts/m4_telescope_replay.py \
  --workers "$SLURM_CPUS_PER_TASK" "$@"
