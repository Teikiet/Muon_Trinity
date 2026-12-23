#!/bin/bash
#SBATCH --job-name=tbr_m7_prod_rays
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --array=0-199%20
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --output=/scratch/general/vast/u1520754/tbr/m7_prod/logs/rays_%A_%a.out
set -euo pipefail
root=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
py=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
work=/scratch/general/vast/u1520754/tbr/m7_prod
archive=/scratch/general/vast/u1520754/tbr/Telescope_hybrid_scan.npz
mkdir -p "$work/rays" "$work/logs"
cd "$root"
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
echo "rays task=$SLURM_ARRAY_TASK_ID host=$(hostname) head=$(git rev-parse HEAD)"
"$py" -u scripts/m7_production_rays.py --archive "$archive" --output-dir "$work/rays" \
    --task-index "$SLURM_ARRAY_TASK_ID" --task-count 200 --workers 1
