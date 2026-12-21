#!/bin/bash
#SBATCH --job-name=tbr_m7a_gate
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --array=0-199%20
#SBATCH --time=04:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=8
#SBATCH --output=/scratch/general/vast/u1520754/tbr/m7a_gate/logs/%A_%a.out
set -euo pipefail
root=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
work=/scratch/general/vast/u1520754/tbr/m7a_gate
py=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$root"
: "${M7A_EXPECTED_COMMIT:?set M7A_EXPECTED_COMMIT to the gate code commit}"
git diff --quiet "$M7A_EXPECTED_COMMIT" -- scripts/m7a_gate_batch.py scripts/m7a_export_profile.py tbr/atmosphere.py tbr/model.py tbr/exact_tracer.py c8_standalone/driver.cpp c8_standalone/include || { echo "gate source modified; refusing run" >&2; exit 1; }
echo "gate_code_commit=$M7A_EXPECTED_COMMIT current_head=$(git rev-parse HEAD) host=$(hostname)"
if [[ -e "$work/STOP" ]]; then echo 'Gate A stop marker present'; exit 0; fi
index=$SLURM_ARRAY_TASK_ID
if (( index < 100 )); then record=canonical; bin=$((index+1)); else record=exact; bin=$((index-99)); fi
build="$work/build_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "$build"
trap 'rm -f "$build/driver" "$build/primary.txt"; rmdir "$build" 2>/dev/null || true' EXIT
g++ -O3 -std=c++17 -I c8_standalone/include c8_standalone/driver.cpp -o "$build/driver"
"$py" scripts/m7a_export_profile.py primary "$build/primary.txt"
"$py" -u scripts/m7a_gate_batch.py --driver "$build/driver" --profile "$build/primary.txt" --record "$record" --bin "$bin" --work-dir "$work" --workers 7
