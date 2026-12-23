#!/bin/bash
#SBATCH --job-name=tbr_m7_prod_setup
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --output=/scratch/general/vast/u1520754/tbr/m7_prod/logs/setup_%j.out
set -euo pipefail
root=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
py=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
work=/scratch/general/vast/u1520754/tbr/m7_prod
mkdir -p "$work/rays" "$work/bench" "$work/logs"
cd "$root"
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export NUMBA_CACHE_DIR=/scratch/general/vast/u1520754/tbr/numba_cache
echo "setup host=$(hostname) head=$(git rev-parse HEAD)"
g++ --version | head -1
g++ -O3 -std=c++17 -fPIC -shared -Wall -Wextra -I c8_standalone/include \
    c8_standalone/m4_route.cpp -o "$work/m4_route.so"
g++ -O3 -std=c++17 -I /uufs/chpc.utah.edu/common/home/u1520754/corsika \
    ref/dp5_plane_ref.cpp -o "$work/dp5_plane_ref"
"$py" scripts/m7_profile_export.py --output "$work/profile_1m.txt" --step-km 0.001
"$py" scripts/m7_profile_export.py --output "$work/profile_10m.txt" --step-km 0.01
"$py" scripts/m7_production_bench.py --build-c8-cache --library "$work/m4_route.so" \
    --profile-1m "$work/profile_1m.txt" --profile-10m "$work/profile_10m.txt" \
    --cache-1m "$work/c8_1m.cache" --cache-10m "$work/c8_10m.cache"
touch "$work/setup_done"
