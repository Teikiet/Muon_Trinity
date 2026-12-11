#!/bin/bash
# Dump CORSIKA 8's own refractive-index table (N, A, dNdz) so the python
# atmosphere chain can be validated against it bit-for-bit.
#
#   scripts/dump_cpp_table.sh [output_file]
#
# The dump is gated on the CHER_DUMP_TABLE env var inside muon_cherenkov_3d.cpp
# (right after the RefractiveIndexTable is built), so no CORSIKA build or link
# is needed - we only run the installed binary and read a text file it writes.
#
# Cost: ~16 s (PROPOSAL + SIBYLL initialisation dominate; the shower is 100 GeV).
set -euo pipefail

OUT="${1:-/tmp/tbr/ri_dump.txt}"
BIN="${TBR_BIN:-/uufs/chpc.utah.edu/common/home/u1520754/corsika-install/bin/muon_cherenkov_3d}"
ATM="${TBR_ATM:-/uufs/chpc.utah.edu/common/home/soldin-group1/software/corsika-78010/bernlohr/atmprof6.dat}"

mkdir -p "$(dirname "$OUT")" /tmp/tbr/run
cd /tmp/tbr/run

CHER_DUMP_TABLE="$OUT" "$BIN" \
  --pdg 13 --energy 1E2 --zenith 30 --azimuth 270 \
  --injection-height 119990 --observation-level 2944 \
  --emcut 1e7 --mucut 0.9e7 --hadcut 1e7 \
  --cherenkov-projection telescope --telescope-azimuth 270 --telescope-zenith 30 \
  --telescope-radius 1500 --seed 1 --hadronModel SIBYLL-2.3d \
  --atmosphere-file "$ATM" -f /tmp/tbr/run/hits \
  --disable-dispersion --cherenkov-bunch-size 5 --cherenkov-bunch-size-max 5 \
  --emthin 0 --max-weight 1 --cherenkov-plane-table off \
  2>&1 | grep -E 'Refractive-index table|high-resolution|Run time' || true

echo "dumped -> $OUT"
grep -c '^NODE' "$OUT" | sed 's/^/  nodes: /'
grep -c '^PROBE' "$OUT" | sed 's/^/  probes: /'
