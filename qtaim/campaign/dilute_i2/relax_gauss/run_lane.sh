#!/bin/bash
# usage: run_lane.sh <gpu> <lane-file>   -- jobs run one after another on that GPU
#
# Recovery pass: the 57 dilute-I2 seeds re-run with smearing='gauss' (was 'mv'),
# everything else byte-identical to campaign/dilute_i2/relax/.
#
# .done is written ONLY on verified "bfgs converged" -- unlike the first pass, whose lane
# script marked .done for any finished job and so made 51 non-results look complete.
set -uo pipefail
NVHPC="/workspace/opt/nvidia/hpc_sdk/Linux_x86_64/25.11"; MPI="/workspace/openmpi"; QE="/workspace/qe-7.5"
export PATH="$MPI/bin:$NVHPC/compilers/bin:$PATH"
export LD_LIBRARY_PATH="$MPI/lib:$NVHPC/compilers/lib:$NVHPC/math_libs/13.0/lib64:${LD_LIBRARY_PATH:-}"
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/dilute_i2/relax_gauss
GPU=$1; LIST=$2
cd "$T"
NMIN=0; NLOST=0
while read -r TAG <&3; do
  [ -z "$TAG" ] && continue
  if [ -f "$TAG.done" ]; then
    NMIN=$((NMIN+1)); echo "[$(date '+%H:%M:%S')] GPU$GPU SKIP   $TAG (already converged)"; continue
  fi
  echo "[$(date '+%H:%M:%S')] GPU$GPU START $TAG (gauss 0.02, Gamma, I only)"
  # NB: "< /dev/null" is essential -- pw.x inherits this loop's stdin and would otherwise
  # eat the rest of the lane list, silently ending the lane after ONE job (it did).
  CUDA_VISIBLE_DEVICES=$GPU mpirun --allow-run-as-root -np 1 "$QE/bin/pw.x" -nk 1 -nd 1 -nb 1 -nt 1 \
      -inp "$TAG.in" > "$TAG.out" 2>&1 < /dev/null
  NSCF=$(grep -c 'convergence has been achieved' "$TAG.out")
  NSTEP=$(grep -c 'Total force' "$TAG.out")
  NFF=$(grep -c 'Minimization algorithm failed' "$TAG.out")
  E=$(grep '^!' "$TAG.out" | tail -1 | awk '{print $NF=="Ry" ? $(NF-1) : $5}')
  [ -z "$E" ] && E="none"
  if grep -q "bfgs converged" "$TAG.out"; then
    V="MINIMUM (geometry converged)"; touch "$TAG.done"; NMIN=$((NMIN+1)); rm -rf "tmp_g$TAG"
  elif ! grep -q "JOB DONE" "$TAG.out"; then
    V="RUNNING / no JOB DONE (not a result)"; NLOST=$((NLOST+1))
  elif [ "$NSCF" -eq 0 ]; then
    V="FAILED (first SCF; not a result)"; NLOST=$((NLOST+1))
  else
    V="ABORTED (SCF failed after $NSTEP steps; not a result)"; NLOST=$((NLOST+1))
  fi
  echo "[$(date '+%H:%M:%S')] GPU$GPU END   $TAG -> $V | SCF $NSCF | Fermi-fail $NFF | E $E Ry"
done 3< "$LIST"
echo "[$(date '+%H:%M:%S')] LANE GPU$GPU COMPLETE: $NMIN minima, $NLOST lost"
