#!/bin/bash
# Phase 14 progress: per run, the stage it is in (cool 1 / anneal / cool 2 windows) and done count.
cd "$(dirname "$0")"
n=0
for f in logs/log.*_a*_t*; do
  [ -e "$f" ] || continue
  o=${f#logs/log.}
  if [ -s data/glass_$o.data ]; then n=$((n+1)); continue; fi
  p1=$(grep -c "^[0-9]* [0-9]* [0-9.]*$" data/prof_${o}_1.dat 2>/dev/null)
  an=$(grep -vc "^#" data/anneal_$o.dat 2>/dev/null)
  p2=$(grep -c "^[0-9]* [0-9]* [0-9.]*$" data/prof_${o}_2.dat 2>/dev/null)
  printf "%-42s cool1 %3s win  anneal %4s x20tau  cool2 %3s win\n" "$o" "${p1:-0}" "${an:-0}" "${p2:-0}"
done
echo "done: $n/30   lmp running: $(pgrep -c lmp)"
