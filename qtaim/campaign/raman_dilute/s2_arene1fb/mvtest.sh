#!/bin/bash
set -uo pipefail
cd "$(dirname "$0")"
for t in mv004 mv003; do
  CUDA_VISIBLE_DEVICES=1 mpirun --allow-run-as-root -np 1 /workspace/qe-7.5/bin/pw.x -nk 1 -nd 1 -nb 1 -nt 1 -inp $t.in > $t.out 2>&1
  echo "$t: conv=$(grep -c 'convergence has been achieved' $t.out) iters=$(grep -c 'iteration #' $t.out) $(grep '^!' $t.out|tail -1)"
done
