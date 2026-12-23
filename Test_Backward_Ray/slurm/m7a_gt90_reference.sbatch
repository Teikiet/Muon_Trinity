#!/bin/bash
#SBATCH --job-name=tbr_m7a_gt90
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --array=0-199%20
#SBATCH --time=04:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=8
#SBATCH --output=/scratch/general/vast/u1520754/tbr/m7a_gt90/logs/%A_%a.out
set -euo pipefail
root=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
work=/scratch/general/vast/u1520754/tbr/m7a_gt90
py=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$root"
: "${M7A_GT90_COMMIT:?set M7A_GT90_COMMIT}"
git diff --quiet "$M7A_GT90_COMMIT" -- scripts/m7a_gt90_reference.py scripts/m7a_gate_batch.py tbr/atmosphere.py tbr/model.py tbr/exact_tracer.py results/M7a_gt90_canonical_20261223.csv results/M7a_gt90_exact_20261223.csv || { echo 'diagnostic source changed' >&2; exit 1; }
echo "diagnostic_commit=$M7A_GT90_COMMIT host=$(hostname)"
index=$SLURM_ARRAY_TASK_ID
if (( index < 100 )); then record=canonical; bin=$((index+1)); else record=exact; bin=$((index-99)); fi
"$py" -u scripts/m7a_gt90_reference.py --record "$record" --bin "$bin" --work-dir "$work" --workers 7
