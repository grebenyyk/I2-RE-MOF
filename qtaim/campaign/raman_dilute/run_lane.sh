#!/bin/bash
# usage: run_lane.sh <gpu> <tag> [<tag> ...]   -- systems run one after another on that GPU
#
# Full chain per system, every stage idempotent and restartable:
#   stage 1  rerelax_<tag>.in   tight I-only re-relaxation, 4x4x2, conv_thr 1e-9, forc 1e-5
#   stage 2  scf_loaded.in      clean SCF at the final geometry, 4x4x2, conv_thr 1e-9
#   stage 3  12 displaced SCFs + 6x6 Hessian + bond-polarizability activities
#
# .done markers are written ONLY on verified convergence, so a re-run skips real work and
# redoes whatever died. Each finished stage prints ONE status line with an explicit outcome:
#   MINIMUM / SCF CONVERGED  -> valid result
#   ABORTED  some geometry steps done, then an SCF failed      -> NOT a result
#   FAILED   the very first SCF failed, geometry never moved   -> NOT a result
#   RUNNING  no JOB DONE yet (killed / node died)              -> NOT a result
set -uo pipefail
NVHPC="/workspace/opt/nvidia/hpc_sdk/Linux_x86_64/25.11"; MPI="/workspace/openmpi"; QE="/workspace/qe-7.5"
export PATH="$MPI/bin:$NVHPC/compilers/bin:$PATH"
export LD_LIBRARY_PATH="$MPI/lib:$NVHPC/compilers/lib:$NVHPC/math_libs/13.0/lib64:${LD_LIBRARY_PATH:-}"
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute
GPU=$1; shift
cd "$T"

run_pw () {   # run_pw <dir> <inp> <out>
  ( cd "$1" && CUDA_VISIBLE_DEVICES=$GPU mpirun --allow-run-as-root -np 1 "$QE/bin/pw.x" \
      -nk 1 -nd 1 -nb 1 -nt 1 -inp "$2" > "$3" 2>&1 )
}
outcome () {   # outcome <out> <relax|scf>  -> echoes the verdict line
  local NSCF NSTEP E
  NSCF=$(grep -c 'convergence has been achieved' "$1")
  NSTEP=$(grep -c 'Total force' "$1")
  E=$(grep '^!' "$1" | tail -1)
  if [ "$2" = relax ] && grep -q "bfgs converged" "$1"; then echo "MINIMUM (bfgs converged) | SCF cycles $NSCF | $E"
  elif [ "$2" = scf ] && grep -q 'convergence has been achieved' "$1"; then echo "SCF CONVERGED | iterations $NSCF | $E"
  elif ! grep -q "JOB DONE" "$1"; then echo "RUNNING / no JOB DONE (not a result) | SCF cycles $NSCF | $E"
  elif [ "$NSCF" -eq 0 ]; then echo "FAILED (first SCF; not a result) | $E"
  else echo "ABORTED (SCF failed after $NSTEP geometry steps; not a result) | SCF cycles $NSCF | $E"; fi
}

for TAG in "$@"; do
  d="$T/$TAG"
  # ---------------- stage 1: tight re-relaxation ----------------
  if [ -f "$d/rerelax.done" ]; then
    echo "[$(date '+%H:%M:%S')] GPU$GPU SKIP   rerelax $TAG (already converged)"
  else
    echo "[$(date '+%H:%M:%S')] GPU$GPU START rerelax $TAG (442, I only, conv 1e-9)"
    run_pw "$d" "rerelax_$TAG.in" "rerelax_$TAG.out"
    V=$(outcome "$d/rerelax_$TAG.out" relax)
    case "$V" in MINIMUM*) touch "$d/rerelax.done" ;; esac
    echo "[$(date '+%H:%M:%S')] GPU$GPU END   rerelax $TAG -> $V"
  fi
  [ -f "$d/rerelax.done" ] || { echo "[$(date '+%H:%M:%S')] GPU$GPU STOP   $TAG: no converged re-relaxation, skipping the rest"; continue; }

  # ---------------- stage 2: SCF at the final geometry ----------------
  if [ ! -f "$d/scf_loaded.in" ]; then python3 "$T/gen_scf_loaded_dilute.py" "$TAG"; fi
  if [ -f "$d/scf_loaded.done" ]; then
    echo "[$(date '+%H:%M:%S')] GPU$GPU SKIP   scf_loaded $TAG (already converged)"
  else
    echo "[$(date '+%H:%M:%S')] GPU$GPU START scf_loaded $TAG (442, conv 1e-9, restart from the re-relax save)"
    run_pw "$d" "scf_loaded.in" "scf_loaded.out"
    V=$(outcome "$d/scf_loaded.out" scf)
    case "$V" in SCF\ CONVERGED*) touch "$d/scf_loaded.done"
                                rm -rf "$d/tmp_rerelax" ;;   # the re-relax save is pure scratch now
    esac
    echo "[$(date '+%H:%M:%S')] GPU$GPU END   scf_loaded $TAG -> $V"
  fi
  [ -f "$d/scf_loaded.done" ] || { echo "[$(date '+%H:%M:%S')] GPU$GPU STOP   $TAG: final geometry not SCF-converged at 1e-9, skipping the FD set"; continue; }

  # ---------------- stage 3: finite differences + Hessian + Raman ----------------
  if [ ! -f "$d/raman/tags.txt" ]; then
    RAMAN_GPUS=$GPU python3 "$T/raman_driver_dilute.py" gen "$TAG" || { echo "[$(date '+%H:%M:%S')] GPU$GPU STOP   $TAG: gen failed"; continue; }
  fi
  RAMAN_GPUS=$GPU python3 "$T/raman_driver_dilute.py" run "$TAG"
  RAMAN_GPUS=$GPU python3 "$T/raman_driver_dilute.py" status "$TAG"
  RAMAN_GPUS=$GPU python3 "$T/raman_driver_dilute.py" hessian "$TAG" 2>&1 | tail -25
  RAMAN_GPUS=$GPU python3 "$T/raman_driver_dilute.py" raman "$TAG"  2>&1 | tail -12
done
echo "[$(date '+%H:%M:%S')] LANE GPU$GPU COMPLETE"
