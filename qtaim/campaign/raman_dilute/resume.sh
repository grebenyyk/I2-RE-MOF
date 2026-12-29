#!/bin/bash
# resume.sh -- relaunch both lanes after a node death / killed job. Everything is idempotent:
# .done markers (written only on verified convergence) are skipped, unfinished stages restart.
#   bash resume.sh          # relaunch both lanes
#   bash status.sh          # look first
set -uo pipefail
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute
cd "$T"
if pgrep -f 'pw.x' > /dev/null 2>&1; then
  echo "pw.x already running -- not relaunching. Stop it first if this is wrong."; exit 1
fi
# s1 + s3 share GPU0 (s3 starts when s1 finishes); s2 owns GPU1
nohup bash run_lane.sh 0 s1_carbox58 s3_arene3fa >> lane0.log 2>&1 &
sleep 2
nohup bash run_lane.sh 1 s2_arene1fb >> lane1.log 2>&1 &
sleep 5
echo "relaunched:"; pgrep -af 'run_lane.sh' | sed 's/^/  /'
