#!/bin/bash
# queue_after_raman.sh -- wait until the Raman campaign has produced all three final
# spectra (raman/raman_activities.npy for s1, s2, s3), then launch the recovery lanes.
# The two L40S are the constraint, so the recovery pass must not compete with the
# 4x4x2 finite-difference SCFs.
set -uo pipefail
R=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss
cd "$T"
echo "[$(date '+%H:%M:%S')] watcher armed: waiting for the Raman FD sets to finish"
while true; do
  ok=1
  for s in s1_carbox58 s2_arene1fb s3_arene3fa; do
    [ -f "$R/$s/raman/raman_activities.npy" ] || ok=0
  done
  if [ "$ok" -eq 1 ]; then
    echo "[$(date '+%H:%M:%S')] all three Raman spectra done -> launching the recovery lanes"
    bash resume.sh
    exit 0
  fi
  sleep 300
done
