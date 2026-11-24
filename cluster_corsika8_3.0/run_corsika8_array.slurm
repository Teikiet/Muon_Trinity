#!/bin/bash
# Run one CORSIKA 8.3 shower from one row of the CORSIKA 7 parameter CSV.
#
# CSV columns:
# particle_id,energy,random_seed,zenith,azimuth,injection_height
#
# CORSIKA 7 -> CORSIKA 8 mapping:
#   particle 6 (mu-)       -> PDG 13
#   energy                  -> GeV, unchanged
#   random_seed            -> --seed
#   zenith, azimuth        -> --zenith, --azimuth
#   injection_height       -> --injection-height, converted cm -> m
#   OBSLEV 294400 cm       -> --observation-level 2944 m
#   TELESCOPE radius 1500 cm -> --telescope-radius 15 m

#SBATCH --account=owner-guest
#SBATCH --partition=kingspeak-guest
#SBATCH --time=05:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=6G
#SBATCH --job-name=corsika8_array
#SBATCH --output=/scratch/general/vast/u1520754/log/corsika8_array_%A_%a.out
#SBATCH --error=/scratch/general/vast/u1520754/log/corsika8_array_%A_%a.err

set -euo pipefail

PARAMETERS=${1:?Usage: sbatch --array=... run_corsika8_array.slurm PARAMETERS.csv [OUTPUT_ROOT]}
TASK_ID=${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}
BASE_DIR=/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/cluster_corsika8_3.0
EXEC=/uufs/chpc.utah.edu/common/home/u1520754/corsika-install/bin/muon_cherenkov_3d
PYTHIA8DATA=/uufs/chpc.utah.edu/common/home/u1520754/corsika-install/share/Pythia8/xmldoc

if [[ ! -f "$PARAMETERS" ]]; then
    echo "ERROR: parameter file not found: $PARAMETERS" >&2
    exit 1
fi
if [[ ! -x "$EXEC" ]]; then
    echo "ERROR: CORSIKA 8 executable not found: $EXEC" >&2
    exit 1
fi

ROW=$(sed -n "$((TASK_ID + 1))p" "$PARAMETERS" | tr -d '\r')
if [[ -z "$ROW" ]]; then
    echo "ERROR: no parameter row for array task $TASK_ID" >&2
    exit 1
fi

IFS=',' read -r particle_id energy random_seed zenith azimuth injection_height extra <<< "$ROW"
if [[ -n "${extra:-}" || -z "${injection_height:-}" ]]; then
    echo "ERROR: expected six CSV fields, got: $ROW" >&2
    exit 1
fi

if ! awk -v z="$zenith" 'BEGIN {
    exit !(z ~ /^[-+]?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/)
}'; then
    echo "ERROR: invalid zenith angle: $zenith" >&2
    exit 1
fi

ZENITH_NAME=$(awk -v z="$zenith" 'BEGIN {
    printf "%.15g", z + 0.0
}')
OUTPUT_ROOT=${2:-/scratch/general/vast/u1520754/corsika8_array_results_zen${ZENITH_NAME}}
TASK_DIR="$OUTPUT_ROOT/task_${TASK_ID}"

mkdir -p "$TASK_DIR"
rm -rf "$TASK_DIR/cherenkov_hits" "$TASK_DIR/cherenkov_hits.dat"
rm -f "$TASK_DIR"/parameters.csv "$TASK_DIR"/command.txt \
    "$TASK_DIR"/corsika.log "$TASK_DIR"/runtime_seconds.txt

case "$particle_id" in
    5)  pdg=-13 ;;  # CORSIKA 7 mu+
    6)  pdg=13 ;;   # CORSIKA 7 mu-
    14) pdg=2212 ;; # CORSIKA 7 proton
    *)
        echo "ERROR: unsupported CORSIKA 7 particle ID '$particle_id'." >&2
        echo "Supported IDs: 5 (mu+), 6 (mu-), 14 (proton)." >&2
        exit 1
        ;;
esac

injection_height_m=$(awk -v height_cm="$injection_height" \
    'BEGIN { if (height_cm !~ /^[-+]?[0-9.]+([eE][-+]?[0-9]+)?$/) exit 1;
             printf "%.12g", height_cm / 100.0 }') || {
    echo "ERROR: invalid injection height in cm: $injection_height" >&2
    exit 1
}

printf '%s\n' "$ROW" > "$TASK_DIR/parameters.csv"
cat > "$TASK_DIR/metadata.txt" <<EOF
corsika7_particle_id=$particle_id
corsika8_pdg=$pdg
energy_GeV=$energy
random_seed=$random_seed
zenith_deg=$zenith
azimuth_deg=$azimuth
injection_height_cm=$injection_height
injection_height_m=$injection_height_m
observation_level_m=2944
telescope_radius_m=15
EOF

cd "$TASK_DIR"
export PYTHIA8DATA
export PATH=/uufs/chpc.utah.edu/common/home/u1520754/corsika-install/bin:$PATH

COMMAND=(
    "$EXEC"
    --pdg "$pdg"
    --energy "$energy"
    --zenith "$zenith"
    --azimuth "$azimuth"
    --injection-height "$injection_height_m"
    --observation-level 2944
    --emcut 0.015
    --mucut 0.3
    --hadcut 0.3
    --cherenkov-projection telescope
    --telescope-azimuth "$azimuth"
    --telescope-zenith "$zenith"
    --telescope-x 0
    --telescope-y 0
    --telescope-z 0
    --telescope-radius 15
    --seed "$random_seed"
    --hadronModel SIBYLL-2.3d
    --cherenkov-output-format eventio
    --max-deflection-angle 0.2
    --atmosphere-file /uufs/chpc.utah.edu/common/home/soldin-group1/software/corsika-78010/bernlohr/atmprof6.dat
    -f cherenkov_hits
    --enable-curvature
    --disable-cherenkov-curved-table
    --cherenkov-wavelength-range 300 700
    --emthin 0
    --max-weight 1
)

printf '%q ' "${COMMAND[@]}" > command.txt
printf '\n' >> command.txt

start_time=$(date +%s.%N)
"${COMMAND[@]}" > corsika.log 2>&1
end_time=$(date +%s.%N)
awk -v start="$start_time" -v end="$end_time" \
    'BEGIN { printf "%.6f\n", end - start }' > runtime_seconds.txt

if [[ ! -f "$TASK_DIR/cherenkov_hits.dat" ]]; then
    echo "ERROR: expected eventio output not found: $TASK_DIR/cherenkov_hits.dat" >&2
    exit 1
fi

echo "CORSIKA 8 task $TASK_ID completed."
echo "Output: $TASK_DIR/cherenkov_hits.dat"
