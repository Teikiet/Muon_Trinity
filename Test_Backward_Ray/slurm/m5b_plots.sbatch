#!/bin/bash
# M5b: the six standalone figures (direction / position / timing / path / optical path / lookup
# steady time), drawn from the map npz by scripts/m5b_plot_map.py.  Submit it with a dependency so it
# runs on CHPC as soon as the table data exists:
#
#   sbatch --dependency=afterok:<map job id> \
#     --export=ALL,TBR_M5B_PHOTONS=$PWD/random_photons_numba_with_returns.npz,\
#     TBR_M5B_MAP_NPZ=/scratch/general/vast/u1520754/tbr/M5b_table_vs_inversion_numawr.npz \
#     slurm/m5b_plots.sbatch
#
#SBATCH --account=owner-guest
#SBATCH --partition=kingspeak-guest
#SBATCH --time=00:40:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --job-name=tbr_m5bplots
#SBATCH --output=/scratch/general/vast/u1520754/log/tbr_m5bplots_%j.out
#SBATCH --error=/scratch/general/vast/u1520754/log/tbr_m5bplots_%j.err

set -euo pipefail

BASE_DIR=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
PY=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python

export MPLBACKEND=Agg
mkdir -p /scratch/general/vast/u1520754/log
cd "$BASE_DIR"

echo "host $(hostname) | record ${TBR_M5B_PHOTONS:-default} | npz ${TBR_M5B_MAP_NPZ:-default} | $(date -Is)"
"$PY" -u scripts/m5b_plot_map.py
echo "done $(date -Is)"
