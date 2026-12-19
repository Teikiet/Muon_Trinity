#!/bin/bash
#SBATCH --job-name=tbr_m5e_capture
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --time=00:35:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=/scratch/general/vast/u1520754/log/tbr_m5e_capture_%j.out

set -euo pipefail
CHPC_HOME=/uufs/chpc.utah.edu/common/home/u1520754
SCRATCH_DIR=${SCRATCH:-/scratch/general/vast/u1520754}
RUN_ID=${SLURM_JOB_ID}_${SLURM_STEP_ID:-batch}
RUN_DIR="$SCRATCH_DIR/tbr/m5e_capture_$RUN_ID"
BUNCH_SIZE=${M5E_BUNCH_SIZE:-5}
mkdir -p "$SCRATCH_DIR/tbr"
mkdir "$RUN_DIR"
cd "$RUN_DIR"
export CHER_DUMP_RAYS="$RUN_DIR/emission_rays.txt"
echo "host $(hostname) | output $RUN_DIR | bunch size $BUNCH_SIZE | $(date -Is)"
"$CHPC_HOME/corsika-install/bin/muon_cherenkov_3d" \
  --pdg 13 --energy 1e7 --zenith 88 --azimuth 270 \
  --injection-height 119990 --observation-level 2944 \
  --emcut 1e7 --mucut 0.9e7 --hadcut 1e7 \
  --cherenkov-projection telescope --cherenkov-output-format csv \
  --telescope-azimuth 270 --telescope-zenith 88 --telescope-radius 15 \
  --seed 1 --hadronModel SIBYLL-2.3d --enable-curvature \
  --atmosphere-file /uufs/chpc.utah.edu/common/home/soldin-group1/software/corsika-78010/bernlohr/atmprof6.dat \
  -f "$RUN_DIR/hits" --cherenkov-bunch-size "$BUNCH_SIZE" --cherenkov-bunch-size-max "$BUNCH_SIZE" \
  --emthin 0 --max-weight 1 --cherenkov-plane-table off --disable-cherenkov-curved-table \
  > run.log 2>&1
dump_rows=$(wc -l < emission_rays.txt)
csv_rows=$(wc -l < cherenkov_hits.csv)
if ((dump_rows == 0 || csv_rows != dump_rows + 1)); then
  echo "Capture incomplete: $dump_rows emission rows, $csv_rows CSV lines" >&2
  exit 1
fi
echo "$dump_rows paired emissions and recorded hits"
rg 'Total Cherenkov hits recorded|Cherenkov yield:|Run time:' run.log
