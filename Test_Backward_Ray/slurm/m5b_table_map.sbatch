#!/bin/bash
# M5b map data: the curve table (one build per photon) and the forward inversion on the same
# photon sample, both branches.  M5B_MAP_ALL=1 uses EVERY photon in the plane (the numba builds
# make that affordable: ~0.02 s per dedicated table instead of 10-25 s).
# Feeds scripts/m5b_plot_map.py, which draws the inversion-vs-table error maps.
#
#   sbatch slurm/m5b_table_map.sbatch                      # stratified sample (30x25, <=2 per cell)
#   M5B_MAP_ALL=1 sbatch --export=ALL,M5B_MAP_ALL=1 slurm/m5b_table_map.sbatch   # every photon
#
#SBATCH --account=owner-guest
#SBATCH --partition=kingspeak-guest
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --job-name=tbr_m5bmap
#SBATCH --output=/scratch/general/vast/u1520754/log/tbr_m5bmap_%j.out
#SBATCH --error=/scratch/general/vast/u1520754/log/tbr_m5bmap_%j.err

set -euo pipefail

BASE_DIR=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
PY=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
SCRATCH_DIR=/scratch/general/vast/u1520754/tbr

mkdir -p /scratch/general/vast/u1520754/log "$SCRATCH_DIR" "$BASE_DIR/plot"
cd "$BASE_DIR"

export M5B_N_PROC="${SLURM_CPUS_PER_TASK:-16}"
# One numba thread per worker: the kernel uses prange, and 16 workers x 16 threads on 16 cores is
# slower than 16 workers x 1 thread (measured 19 ms vs 28 ms per job).
export NUMBA_NUM_THREADS="${NUMBA_NUM_THREADS:-1}"
# The full-record npz is ~50 MB: keep it on scratch (the plot script reads the same path).
export TBR_M5B_MAP_NPZ="${TBR_M5B_MAP_NPZ:-$SCRATCH_DIR/M5b_table_vs_inversion.npz}"

echo "host $(hostname)  cpus $M5B_N_PROC  all=${M5B_MAP_ALL:-0}  npz $TBR_M5B_MAP_NPZ  $(date -Is)"
"$PY" scripts/m5b_table_map.py
echo "done $(date -Is)"
