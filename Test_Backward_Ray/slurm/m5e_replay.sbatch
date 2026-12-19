#!/bin/bash
#SBATCH --job-name=tbr_m5e_replay
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --time=00:25:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=7
#SBATCH --output=/scratch/general/vast/u1520754/log/tbr_m5e_replay_%j.out

set -euo pipefail
CHPC_HOME=/uufs/chpc.utah.edu/common/home/u1520754
export OPENBLAS_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
cd "$CHPC_HOME/Muon_Trinity/Test_Backward_Ray"
echo "host $(hostname) | $(date -Is)"
"$CHPC_HOME/miniconda3/bin/python" -u scripts/m5e_plane_replay.py \
  --workers "$SLURM_CPUS_PER_TASK" "$@"
