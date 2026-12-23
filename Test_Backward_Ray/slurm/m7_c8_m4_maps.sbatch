#!/bin/bash
#SBATCH --job-name=tbr_c8_m4_maps
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --output=/scratch/general/vast/u1520754/tbr/tbr_c8_m4_maps_%j.out
set -euo pipefail
root=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
py=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
scratch=/scratch/general/vast/u1520754/tbr
work="$scratch/c8_m4_maps_${SLURM_JOB_ID}"
mkdir -p "$work"
cd "$root"
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
git rev-parse HEAD
hostname
lscpu
g++ --version
g++ -O3 -std=c++17 -fPIC -shared -Wall -Wextra -I c8_standalone/include \
    c8_standalone/map_lookup.cpp -o "$work/map.so"
"$py" scripts/m7a_export_profile.py primary "$work/primary.txt"
"$py" -u scripts/m7_c8_m4_hybrid.py --library "$work/map.so" --profile "$work/primary.txt" \
    --historical "$scratch/Telescope_hybrid_scan.npz" --output "$work/hybrid.npz" --workers 2 &
hybrid_pid=$!
"$py" -u scripts/m7_c8_m4_replay.py --library "$work/map.so" --profile "$work/primary.txt" \
    --map "$scratch/M5b_table_vs_inversion_numawr.npz" --output "$work/canonical.npz" \
    --workers "$((SLURM_CPUS_PER_TASK-2))"
wait "$hybrid_pid"
"$py" scripts/m7_c8_m4_maps.py --canonical "$work/canonical.npz" --hybrid "$work/hybrid.npz" \
    --historical "$scratch/Telescope_hybrid_scan.npz"
