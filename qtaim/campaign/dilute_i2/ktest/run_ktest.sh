#!/bin/bash
# usage: run_ktest.sh <gpu> <tag> [<gpu> <tag> ...]   -- jobs with the same gpu run one after another
set -uo pipefail
NVHPC="/workspace/opt/nvidia/hpc_sdk/Linux_x86_64/25.11"; MPI="/workspace/openmpi"; QE="/workspace/qe-7.5"
export PATH="$MPI/bin:$NVHPC/compilers/bin:$PATH"
export LD_LIBRARY_PATH="$MPI/lib:$NVHPC/compilers/lib:$NVHPC/math_libs/13.0/lib64:${LD_LIBRARY_PATH:-}"
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/ktest
cd "$T"
while [ $# -ge 2 ]; do
  GPU=$1; TAG=$2; shift 2
  echo "[$(date '+%H:%M:%S')] GPU$GPU START $TAG"
  CUDA_VISIBLE_DEVICES=$GPU mpirun --allow-run-as-root -np 1 "$QE/bin/pw.x" -nk 1 -nd 1 -nb 1 -nt 1 \
    -inp "$TAG.in" > "$TAG.out" 2>&1
  echo "[$(date '+%H:%M:%S')] GPU$GPU DONE  $TAG  conv=$(grep -c 'convergence has been achieved' "$TAG.out")  $(grep '^!' "$TAG.out" | tail -1)"
done
