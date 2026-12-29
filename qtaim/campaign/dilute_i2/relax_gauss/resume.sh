#!/bin/bash
# resume.sh -- (re)launch both recovery lanes. Idempotent: .done markers are written only
# on verified convergence, so finished minima are skipped and everything else re-runs.
set -uo pipefail
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss
cd "$T"
if pgrep -f 'relax_gauss/.*\.in' >/dev/null 2>&1; then
  echo "a recovery job is already running -- not relaunching."; exit 1
fi
nohup bash "$T/run_lane.sh" 0 "$T/lane0.list" >> "$T/lane0.log" 2>&1 &
sleep 2
nohup bash "$T/run_lane.sh" 1 "$T/lane1.list" >> "$T/lane1.log" 2>&1 &
sleep 3
echo "relaunched:"; pgrep -af 'relax_gauss' | sed 's/^/  /'
