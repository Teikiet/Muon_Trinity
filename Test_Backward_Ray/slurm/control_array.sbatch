#!/bin/bash
# One task = one zenith angle: all 100 azimuths x 10 production heights.
#
#   sbatch --array=0-99 slurm/control_array.sbatch primary
#   sbatch --array=0-99 slurm/control_array.sbatch production
#
# The task writes $OUT_ROOT/control/<model>/theta_<id>.npz and exits 0 at once
# if that file already exists, so a preempted guest job can be resubmitted
# without redoing work (Plan.md 5).  Large products go to scratch, never to git.
#
# Cost: measured 0.7 s (theta=0) .. ~8 s (theta=91.65, ground-blocked) per task,
# well inside the 1 h limit.

#SBATCH --account=owner-guest
#SBATCH --partition=kingspeak-guest
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --job-name=tbr_ctrl
#SBATCH --output=/scratch/general/vast/u1520754/log/tbr_ctrl_%A_%a.out
#SBATCH --error=/scratch/general/vast/u1520754/log/tbr_ctrl_%A_%a.err

set -euo pipefail

MODEL=${1:-primary}
TASK_ID=${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required - submit with --array=0-99}
TAG=${2:-}
ATOL_TAU=${3:-1e-3}
TOL_RADIUS=${4:-1e-4}
THETA_LO=${5:-}
THETA_HI=${6:-}
BASE_DIR=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray

mkdir -p /scratch/general/vast/u1520754/log
cd "$BASE_DIR"

ARGS=(--model "$MODEL" --task "$TASK_ID" --atol-tau "$ATOL_TAU"
      --tol-radius "$TOL_RADIUS")
[[ -n "$TAG" ]] && ARGS+=(--tag "$TAG")
[[ -n "$THETA_LO" && -n "$THETA_HI" ]] && ARGS+=(--theta-range "$THETA_LO" "$THETA_HI")

echo "host $(hostname)  model $MODEL  tag '${TAG:-none}'  task $TASK_ID  $(date -Is)"
python3 scripts/gen_control.py "${ARGS[@]}"
echo "done $(date -Is)"
