#!/bin/bash
#SBATCH --job-name=tbr_hybrid_scan
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --time=00:40:00
#SBATCH --mem=20G
#SBATCH --cpus-per-task=8
#SBATCH --output=/scratch/general/vast/u1520754/log/tbr_hybrid_scan_%j.out

set -euo pipefail
CHPC_HOME=/uufs/chpc.utah.edu/common/home/u1520754
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export NUMBA_CACHE_DIR="${SCRATCH:-/scratch/general/vast/u1520754}/tbr/numba_cache"
export MPLBACKEND=Agg
cd "$CHPC_HOME/Muon_Trinity/Test_Backward_Ray"
echo "host $(hostname) | $(date -Is)"
"$CHPC_HOME/miniconda3/bin/python" -u scripts/telescope_hybrid_scan.py   --workers "$SLURM_CPUS_PER_TASK" "$@"
