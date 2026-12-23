#!/bin/bash
#SBATCH --job-name=tbr_m7_prod_bench
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --array=0-199%20
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --output=/scratch/general/vast/u1520754/tbr/m7_prod/logs/bench_%A_%a.out
set -euo pipefail
root=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
py=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
work=/scratch/general/vast/u1520754/tbr/m7_prod
mkdir -p "$work/bench" "$work/logs"
cd "$root"
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export NUMBA_CACHE_DIR=/scratch/general/vast/u1520754/tbr/numba_cache
echo "bench task=$SLURM_ARRAY_TASK_ID host=$(hostname) head=$(git rev-parse HEAD)"
"$py" -u scripts/m7_production_bench.py \
    --rays "$work/rays/rays_task_$(printf '%03d' "$SLURM_ARRAY_TASK_ID").npz" \
    --output "$work/bench/bench_task_$(printf '%03d' "$SLURM_ARRAY_TASK_ID").npz" \
    --library "$work/m4_route.so" \
    --profile-1m "$work/profile_1m.txt" --profile-10m "$work/profile_10m.txt" \
    --cache-1m "$work/c8_1m.cache" --cache-10m "$work/c8_10m.cache" \
    --nodes 500,800 --reps 32
