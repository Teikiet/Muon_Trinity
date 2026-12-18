#!/bin/bash
# M5b: the like-for-like head-to-head (table vs ExactTracer vs the forward inversion on
# IDENTICAL photons, one model).  One node, all cores: the per-photon table builds in
# stage B/C/D are the only heavy part (0.2-30 s each at n_p=500), and the script
# parallelises them with a process pool sized from --cpus-per-task.
#
#   sbatch slurm/m5b_headtohead.sbatch
#   M5B_N_TABLE=400 sbatch --export=ALL,M5B_N_TABLE=400 slurm/m5b_headtohead.sbatch
#
# Products: results/M5b_headtohead.csv (small, committed) and
# $SCRATCH/tbr/M5b_headtohead.npz (the 100k-photon arrays, ~14 MB, not committed).
# Re-running is cheap and idempotent: the script overwrites both.

#SBATCH --account=owner-guest
#SBATCH --partition=kingspeak-guest
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --job-name=tbr_m5b
#SBATCH --output=/scratch/general/vast/u1520754/log/tbr_m5b_%j.out
#SBATCH --error=/scratch/general/vast/u1520754/log/tbr_m5b_%j.err

set -euo pipefail

BASE_DIR=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
PY=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
SCRATCH_DIR=/scratch/general/vast/u1520754/tbr

mkdir -p /scratch/general/vast/u1520754/log "$SCRATCH_DIR"
cd "$BASE_DIR"

export TBR_M5B_NPZ="$SCRATCH_DIR/M5b_headtohead.npz"
export M5B_N_PROC="${SLURM_CPUS_PER_TASK:-16}"

echo "host $(hostname)  cpus $M5B_N_PROC  record $(ls -l random_photons_exact.npz | awk '{print $5}') bytes  $(date -Is)"
"$PY" scripts/m5b_headtohead.py
echo "done $(date -Is)"
