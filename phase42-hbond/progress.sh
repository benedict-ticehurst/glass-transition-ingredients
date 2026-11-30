#!/bin/bash
# Phase 42 progress: finished runs per arm, running jobs, recent errors
cd "$(dirname "$0")"
echo "Phase 42 (Track C, reversible bonds)  $(date +%H:%M)   lmp running: $(pgrep -c -x lmp)"
for a in lj k1t1600 k1t5400 k1t21600 k5t5400 k5t21600; do
  printf "  %-9s ann %d/8  ref %d/8\n" $a $(ls data/glass_${a}_s*_ann.data 2>/dev/null | wc -l) $(ls data/glass_${a}_s*_ref.data 2>/dev/null | wc -l)
done
echo "  done $(ls data/glass_*_s*_*.data 2>/dev/null | wc -l)/96"
grep -l "ERROR" logs/log.* 2>/dev/null | head -3
[ -f logs/run_hb42.out ] && tail -1 logs/run_hb42.out
