#!/bin/bash
set -uo pipefail
NVHPC="/workspace/opt/nvidia/hpc_sdk/Linux_x86_64/25.11"; MPI="/workspace/openmpi"
export PATH="$MPI/bin:$NVHPC/compilers/bin:$PATH"
export LD_LIBRARY_PATH="$MPI/lib:$NVHPC/compilers/lib:$NVHPC/math_libs/13.0/lib64:${LD_LIBRARY_PATH:-}"
cd /workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/decomp_442
CUDA_VISIBLE_DEVICES=0 mpirun --allow-run-as-root -np 1 /workspace/qe-7.5/bin/pw.x -nk 1 -nd 1 -nb 1 -nt 1 \
  -inp dc442_loaded_adduct.in > dc442_loaded_adduct.out 2>&1
echo "[$(date '+%H:%M:%S')] dc442_loaded_adduct conv=$(grep -c 'convergence has been achieved' dc442_loaded_adduct.out)"
