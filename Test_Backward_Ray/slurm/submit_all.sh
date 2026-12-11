#!/bin/bash
# Submit the M3 control-set generation on CHPC, then merge when it is done.
#
#   slurm/submit_all.sh                 # both models as two 100-task arrays + merge
#   slurm/submit_all.sh primary         # one model only
#   slurm/submit_all.sh --local 16      # no Slurm: 16 parallel local workers
#
# The merge job runs only after both arrays succeed (--dependency=afterok), and
# merge_results.py itself is idempotent (it refuses to summarise a partial set).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_DIR="$(cd "$HERE/.." && pwd)"
cd "$BASE_DIR"

MODELS=(primary production)

if [[ "${1:-}" == "--local" ]]; then
  JOBS="${2:-16}"
  echo "local mode: $JOBS parallel workers, no Slurm"
  for m in "${MODELS[@]}"; do
    echo "== model $m"
    seq 0 99 | xargs -P "$JOBS" -I{} python3 scripts/gen_control.py --model "$m" --task {}
  done
  python3 scripts/merge_results.py --model both
  exit 0
fi

# --tight: the M4 grazing band, tighter tolerances, into control_TIGHT/ (the M3
# outputs are untouched because the tag is part of the path, so the skip-if-exists
# rule still protects a preempted job).
if [[ "${1:-}" == "--tight" ]]; then
  MODEL="${2:-primary}"
  jid=$(sbatch --parsable --array=0-99 "$HERE/control_array.sbatch" \
        "$MODEL" TIGHT 1e-6 1e-5 85 92)
  echo "tight control array  model=$MODEL  tag=TIGHT  jobid=$jid"
  echo "merge:  python3 scripts/merge_results.py --model $MODEL --tag TIGHT --prefix M4_tight"
  exit 0
fi

if [[ -n "${1:-}" ]]; then
  MODELS=("$1")
fi

ids=()
for m in "${MODELS[@]}"; do
  jid=$(sbatch --parsable --array=0-99 "$HERE/control_array.sbatch" "$m")
  echo "control array  model=$m  jobid=$jid"
  ids+=("$jid")
done

dep=$(IFS=:; echo "${ids[*]}")
merge=$(sbatch --parsable --dependency=afterok:"$dep" \
  --job-name=tbr_merge --account=owner-guest --partition=kingspeak-guest \
  --time=00:30:00 --mem=8G \
  --output=/scratch/general/vast/u1520754/log/tbr_merge_%j.out \
  --error=/scratch/general/vast/u1520754/log/tbr_merge_%j.err \
  --wrap "cd $BASE_DIR && python3 scripts/merge_results.py --model both")
echo "merge jobid=$merge (afterok $dep)"
echo
echo "watch:  squeue -u \$USER"
echo "merge:  python3 scripts/merge_results.py --model both   # after the arrays finish"
