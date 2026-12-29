#!/bin/bash
# usage: run_scf_test.sh <gpu> <name> [<name> ...]  -- single SCFs, sequential on that GPU
set -uo pipefail
NVHPC="/workspace/opt/nvidia/hpc_sdk/Linux_x86_64/25.11"; MPI="/workspace/openmpi"; QE="/workspace/qe-7.5"
export PATH="$MPI/bin:$NVHPC/compilers/bin:$PATH"
export LD_LIBRARY_PATH="$MPI/lib:$NVHPC/compilers/lib:$NVHPC/math_libs/13.0/lib64:${LD_LIBRARY_PATH:-}"
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/scf_test
GPU=$1; shift
cd "$T"
for TAG in "$@"; do
  echo "[$(date '+%H:%M:%S')] GPU$GPU START $TAG"
  CUDA_VISIBLE_DEVICES=$GPU mpirun --allow-run-as-root -np 1 "$QE/bin/pw.x" -nk 1 -nd 1 -nb 1 -nt 1 -inp "$TAG.in" > "$TAG.out" 2>&1
  N=$(grep -c 'iteration #' "$TAG.out")
  if grep -q 'convergence has been achieved' "$TAG.out"; then V="SCF CONVERGED"; else V="SCF NOT CONVERGED"; fi
  echo "[$(date '+%H:%M:%S')] GPU$GPU END   $TAG  -> $V in $N iterations | $(grep '^!' "$TAG.out" | tail -1)"
done
