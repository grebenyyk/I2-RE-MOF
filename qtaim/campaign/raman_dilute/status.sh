#!/bin/bash
# status.sh -- one screen, all three systems, all three stages.
set -uo pipefail
T=/workspace/dimitry/calc/qe/i2_mof/qtaim/campaign/raman_dilute
cd "$T"
printf '%-14s %-22s %-22s %-16s %s\n' SYSTEM "STAGE1 rerelax" "STAGE2 scf_loaded" "STAGE3 FD set" last-line
for TAG in s1_carbox58 s2_arene1fb s3_arene3fa; do
  d="$T/$TAG"
  if   [ -f "$d/rerelax.done" ]; then s1="done  $(grep -c 'Total force' $d/rerelax_$TAG.out) steps"
  elif [ -f "$d/rerelax_$TAG.out" ]; then
    if grep -q 'bfgs converged' "$d/rerelax_$TAG.out"; then s1="CONVERGED (no .done?)"
    elif ! grep -q 'JOB DONE' "$d/rerelax_$TAG.out"; then s1="running $(grep -c 'Total force' $d/rerelax_$TAG.out) steps"
    else s1="DEAD: $(grep -c 'convergence has been' $d/rerelax_$TAG.out) SCF ok"; fi
  else s1="not started"; fi
  if   [ -f "$d/scf_loaded.done" ]; then s2="done"
  elif [ -f "$d/scf_loaded.out" ]; then
    if grep -q 'convergence has been achieved' "$d/scf_loaded.out"; then s2="CONVERGED (no .done?)"
    elif ! grep -q 'JOB DONE' "$d/scf_loaded.out"; then s2="running"
    else s2="DEAD"; fi
  else s2="-"; fi
  if   [ -f "$d/raman/tags.txt" ]; then
    n=$(cat "$d/raman/tags.txt" | wc -l); k=$(ls "$d"/raman/*.done 2>/dev/null | wc -l)
    if [ "$k" -eq "$n" ]; then s3="done $k/$n"; else s3="$k/$n done"; fi
  else s3="-"; fi
  last=$(tail -1 "$d/scf_loaded.out" 2>/dev/null | cut -c1-40)
  [ -z "$last" ] && last=$(grep -c 'iteration #' "$d/rerelax_$TAG.out" 2>/dev/null)
  printf '%-14s %-22s %-22s %-16s %s\n' "$TAG" "$s1" "$s2" "$s3" "$last"
done
echo
echo "pw.x running: $(pgrep -fc 'pw.x' 2>/dev/null || echo 0)   GPUs: $(nvidia-smi --query-gpu=index,memory.used,utilization.gpu --format=csv,noheader | tr '\n' ' ')"
echo "lane tails:"; for f in lane0.log lane1.log; do [ -f "$f" ] && echo "  $f: $(tail -1 $f)"; done
