#!/bin/bash
#SBATCH --job-name=tbr_m7_prod_collect
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/scratch/general/vast/u1520754/tbr/m7_prod/logs/collect_%j.out
set -euo pipefail
root=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
py=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
work=/scratch/general/vast/u1520754/tbr/m7_prod
archive=/scratch/general/vast/u1520754/tbr/Telescope_hybrid_scan.npz
cd "$root"
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
echo "collect host=$(hostname) head=$(git rev-parse HEAD)"
n=$(ls "$work/bench"/bench_task_*.npz | wc -l)
echo "bench shards: $n"
"$py" -u scripts/m7_production_collect.py --shards "$work"/bench/bench_task_*.npz \
    --archive "$archive"
"$py" -u scripts/m7_production_plots.py --archive "$archive"
"$py" -u scripts/m7_production_dopri.py --shards "$work"/bench/bench_task_*.npz \
    --binary "$work/dp5_plane_ref" --results results --count 200
"$py" -m pytest tests -q
