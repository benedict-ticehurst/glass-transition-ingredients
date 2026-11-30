#!/bin/bash
# Phase 25 progress: equilibrations and coolings done / running, plus the lowest T reached by each running cooling.
cd "$(dirname "$0")"
ne=$(ls data/equil_h9.5_s*.data data/equil_h6_s*.data 2>/dev/null | wc -l)
nu=$(ls data/glass_h9.5_s*_under.data 2>/dev/null | wc -l)
np_=$(ls data/glass_h6_s*_e0.78_r1e-3.data 2>/dev/null | wc -l)
echo "Stage 1 equilibrated: $ne / 66      Stage 2 cooled: under $nu / 48, plain $np_ / 18"
echo "lmp running: $(pgrep -x lmp | wc -l)    errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
for f in $(ls -t data/cool_*.dat 2>/dev/null | head -16); do
  g=$(echo $f | sed 's/cool_/glass_/;s/\.dat$/.data/'); [ -s "$g" ] && continue
  printf "  %-34s T = %s\n" "$(basename $f .dat)" "$(tail -1 $f | awk '{printf "%.3f", $2}')"
done
