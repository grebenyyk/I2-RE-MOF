#!/bin/bash
# site_status.sh -- the 12-site Raman campaign at a glance.
set -uo pipefail
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute
cd "$T"
printf '%-5s %-24s %-22s %-14s %s\n' SITE "STAGE1 rerelax" "STAGE2 scf" "STAGE3 FD" note
for i in 00 01 02 03 04 05 06 07 08 09 10 11; do
  TAG="s$i"; d="$T/$TAG"
  note=""
  if   [ -f "$d/rerelax.done" ]; then s1="done $(grep -c 'Total force' $d/rerelax_$TAG.out 2>/dev/null)p"
  elif [ -f "$d/rerelax_$TAG.out" ]; then
    if grep -q 'bfgs converged' "$d/rerelax_$TAG.out"; then s1="CONVERGED(no .done)"
    elif ! grep -q 'JOB DONE' "$d/rerelax_$TAG.out"; then
      s1="run $(grep -c 'Total force' $d/rerelax_$TAG.out)p"
      acc=$(grep 'estimated scf accuracy' "$d/rerelax_$TAG.out" | tail -1 | sed 's/.*< *//')
      note="acc $acc"
    else s1="DEAD"; fi
  else s1="queued"; fi
  if   [ -f "$d/scf_loaded.done" ]; then s2="done"
  elif [ -f "$d/scf_loaded.out" ]; then
    if grep -q 'convergence has been achieved' "$d/scf_loaded.out"; then s2="CONVERGED"
    elif ! grep -q 'JOB DONE' "$d/scf_loaded.out"; then s2="running"
    else s2="DEAD"; fi
  else s2="-"; fi
  if   [ -f "$d/raman/tags.txt" ]; then
    n=$(wc -l < "$d/raman/tags.txt"); k=$(ls "$d"/raman/*.done 2>/dev/null | wc -l)
    [ "$k" -eq "$n" ] && s3="done $k/$n" || s3="$k/$n"
  else s3="-"; fi
  [ -f "$d/raman/freqs.npy" ] && note="$(python3 -c "import numpy as np;f=np.load('$d/raman/freqs.npy');print(f'nu(I-I)={f.max():.1f} cm-1')" 2>/dev/null) $note"
  [ -f "$d/MIXED_DEGAUSS_s$i" ] && note="MV->0.04 REGEN $note"
  printf '%-5s %-24s %-22s %-14s %s\n' "$TAG" "$s1" "$s2" "$s3" "$note"
done
echo
echo "pw.x: $(pgrep -c -f 'q[e]-7.5/bin/pw.x' 2>/dev/null || echo 0) | GPUs: $(nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader | tr '\n' ' ')"
for f in lane0.log lane1.log; do [ -f "$f" ] && echo "  $f: $(grep -E 'START|END|STOP' "$f" | tail -1)"; done
