#!/bin/bash
# status.sh -- the Gaussian recovery pass at a glance
set -uo pipefail
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss
cd "$T"
tot=$(cat "$T/lane0.list" "$T/lane1.list" | wc -l)
done_n=$(ls "$T"/*.done 2>/dev/null | wc -l)
echo "gaussian recovery: $done_n / $tot minima converged  (MV pass managed 5/57)"
echo "running: $(pgrep -fc 'pw.x' 2>/dev/null || echo 0) pw.x | GPUs: $(nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader | tr '\n' ' ')"
for f in lane0.log lane1.log; do [ -f "$T/$f" ] && echo "  $f: $(tail -1 "$T/$f")"; done
echo "recent outcomes:"
grep -h "END " "$T/lane0.log" "$T/lane1.log" 2>/dev/null | tail -5 | sed 's/^/  /'
