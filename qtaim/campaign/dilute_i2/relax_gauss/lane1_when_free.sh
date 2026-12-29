#!/bin/bash
# start recovery lane1 on GPU1 as soon as the MV-0.03 width test releases it
set -uo pipefail
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss
while pgrep -f 'mv00[34]\.in' >/dev/null 2>&1; do sleep 60; done
echo "[$(date '+%H:%M:%S')] GPU1 free -> starting recovery lane1"
nohup bash "$T/run_lane.sh" 1 "$T/lane1.list" >> "$T/lane1.log" 2>&1 &
