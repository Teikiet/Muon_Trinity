#!/bin/bash
#SBATCH --job-name=tbr-m4d-curved
#SBATCH --partition=kingspeak-guest
#SBATCH --account=owner-guest
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray/m4d_curvature_slurm_%j.log
set -euo pipefail
run_dir="/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray/m4d_curvature_${SLURM_JOB_ID}"
mkdir -p "$run_dir"
cd "$run_dir"
/uufs/chpc.utah.edu/common/home/u1520754/corsika-install/bin/muon_cherenkov_3d \
  --pdg 13 --energy 1e7 --zenith 88 --azimuth 270 \
  --injection-height 119990 --observation-level 2944 \
  --emcut 1e7 --mucut 0.9e7 --hadcut 1e7 \
  --cherenkov-projection telescope --cherenkov-output-format csv \
  --telescope-azimuth 270 --telescope-zenith 88 --telescope-radius 15 \
  --seed 1 --hadronModel SIBYLL-2.3d --enable-curvature \
  --atmosphere-file /uufs/chpc.utah.edu/common/home/soldin-group1/software/corsika-78010/bernlohr/atmprof6.dat \
  -f "$run_dir/hits" --cherenkov-bunch-size 5 --cherenkov-bunch-size-max 5 \
  --emthin 0 --max-weight 1 --cherenkov-plane-table off > run.log 2>&1
wc -l cherenkov_hits.csv
rg 'Total Cherenkov hits recorded|Cherenkov yield:|curved-route summary|Run time:' run.log
