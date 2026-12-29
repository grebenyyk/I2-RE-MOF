#!/bin/bash
# usage: run_stage.sh <gpu> <tag>   -- one relaxation of the solvated host; prints an explicit outcome
set -uo pipefail
NVHPC="/workspace/opt/nvidia/hpc_sdk/Linux_x86_64/25.11"; MPI="/workspace/openmpi"; QE="/workspace/qe-7.5"
export PATH="$MPI/bin:$NVHPC/compilers/bin:$PATH"
export LD_LIBRARY_PATH="$MPI/lib:$NVHPC/compilers/lib:$NVHPC/math_libs/13.0/lib64:${LD_LIBRARY_PATH:-}"
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/seeds2/gas
GPU=$1; TAG=$2
cd "$T"
echo "[$(date '+%H:%M:%S')] GPU$GPU START $TAG"
CUDA_VISIBLE_DEVICES=$GPU mpirun --allow-run-as-root -np 1 "$QE/bin/pw.x" -nk 1 -nd 1 -nb 1 -nt 1 -inp "$TAG.in" > "$TAG.out" 2>&1
NSCF=$(grep -c 'convergence has been achieved' "$TAG.out"); NSTEP=$(grep -c 'Total force' "$TAG.out")
E=$(grep '^!' "$TAG.out" | tail -1)
if grep -q "bfgs converged" "$TAG.out"; then V="MINIMUM (geometry converged)"
elif ! grep -q "JOB DONE" "$TAG.out"; then V="RUNNING / no JOB DONE (not a result)"
elif [ "$NSCF" -eq 0 ]; then V="FAILED (first SCF cycle did not converge; not a result)"
else V="ABORTED (SCF failed after $NSTEP geometry steps; not a result)"; fi
echo "[$(date '+%H:%M:%S')] GPU$GPU END   $TAG -> $V | SCF cycles converged: $NSCF | last energy: $E"
