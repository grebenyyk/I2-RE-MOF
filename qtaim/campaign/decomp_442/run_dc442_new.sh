#!/bin/bash
set -uo pipefail
NVHPC="/workspace/opt/nvidia/hpc_sdk/Linux_x86_64/25.11"; MPI="/workspace/openmpi"
export PATH="$MPI/bin:$NVHPC/compilers/bin:$PATH"
export LD_LIBRARY_PATH="$MPI/lib:$NVHPC/compilers/lib:$NVHPC/math_libs/13.0/lib64:${LD_LIBRARY_PATH:-}"
QE=/workspace/qe-7.5/bin/pw.x
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/decomp_442
run(){ cd $T && CUDA_VISIBLE_DEVICES=$1 mpirun --allow-run-as-root -np 1 $QE -nk 1 -nd 1 -nb 1 -nt 1 -inp $2.in > $2.out 2>&1
  echo "[$(date '+%H:%M:%S')] $2 conv=$(grep -c 'convergence has been achieved' $2.out)"; }
run 0 dc442_loaded_adduct
run 1 dc442_isubl_act_mol_rd
run 1 dc442_isubl_adduct
wait
echo "DC442-NEW DONE"
