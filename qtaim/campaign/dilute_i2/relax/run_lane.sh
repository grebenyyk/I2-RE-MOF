#!/bin/bash
# usage: run_lane.sh <gpu> <job1> <job2> ...   (jobs run one after another on that GPU)
# Each finished job prints ONE status line with an explicit outcome:
#   MINIMUM   - geometry optimization converged ("bfgs converged") -> valid result, .done written
#   ABORTED   - some geometry steps were done, then an SCF cycle failed -> NOT a result
#   FAILED    - the very first SCF cycle failed, geometry never moved    -> NOT a result
#   RUNNING   - the output has no JOB DONE yet
# The energy printed is the last one QE wrote; for ABORTED/FAILED it belongs to an
# UNCONVERGED geometry and must not be used as a site energy.
set -uo pipefail
NVHPC="/workspace/opt/nvidia/hpc_sdk/Linux_x86_64/25.11"; MPI="/workspace/openmpi"; QE="/workspace/qe-7.5"
export PATH="$MPI/bin:$NVHPC/compilers/bin:$PATH"
export LD_LIBRARY_PATH="$MPI/lib:$NVHPC/compilers/lib:$NVHPC/math_libs/13.0/lib64:${LD_LIBRARY_PATH:-}"
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax
GPU=$1; shift
cd "$T"
for TAG in "$@"; do
  if [ -f "$TAG.done" ]; then continue; fi
  echo "[$(date '+%H:%M:%S')] GPU$GPU START $TAG"
  CUDA_VISIBLE_DEVICES=$GPU mpirun --allow-run-as-root -np 1 "$QE/bin/pw.x" -nk 1 -nd 1 -nb 1 -nt 1 \
    -inp "$TAG.in" > "$TAG.out" 2>&1
  NSCF=$(grep -c 'convergence has been achieved' "$TAG.out")
  NSTEP=$(grep -c 'Total force' "$TAG.out")
  E=$(grep '^!' "$TAG.out" | tail -1 | awk '{print $NF=="Ry" ? $(NF-1) : $5}')
  [ -z "$E" ] && E="none"
  if grep -q "bfgs converged" "$TAG.out"; then
    OUT="MINIMUM (geometry converged)"
    touch "$TAG.done"; rm -rf "tmp_$TAG"
  elif ! grep -q "JOB DONE" "$TAG.out"; then
    OUT="RUNNING / no JOB DONE (not a result)"
  elif [ "$NSCF" -eq 0 ]; then
    OUT="FAILED (first SCF cycle did not converge; not a result)"
  else
    OUT="ABORTED (SCF failed after $NSTEP of the geometry steps; not a result)"
  fi
  echo "[$(date '+%H:%M:%S')] GPU$GPU END   $TAG  -> $OUT  | SCF cycles converged: $NSCF | last energy: $E Ry"
done
echo "[$(date '+%H:%M:%S')] LANE GPU$GPU COMPLETE"
