#!/bin/bash
# Phase 28 progress: coolings done per arm and thickness, running jobs, and the lowest T reached by each running cooling.
cd "$(dirname "$0")"
c() { ls $1 2>/dev/null | wc -l; }
echo "rough: h20 $(c 'data/glass_h20_s*_e0.78_r1e-3.data')/9  h10 $(c 'data/glass_h10_s*_e0.78_r1e-3.data')/12  h6 $(c 'data/glass_h6_s*_e0.78_r1e-3.data')/48"
echo "under 5σ: $(c 'data/glass_h9.5_s*_m4600.data')/48    bulk: $(c 'data/glass_bulkuni_s*.data')/18"
echo "free:  h20 $(ls data/glass_h20_s*.data 2>/dev/null | grep -vc e0.78)/9  h10 $(ls data/glass_h10_s*.data 2>/dev/null | grep -vc e0.78)/12  h6 $(ls data/glass_h6_s*.data 2>/dev/null | grep -vc e0.78)/24"
echo "lmp running: $(pgrep -x lmp | wc -l)    errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)    launched: $([ -f logs/run_energy.out ] && echo yes || echo 'NO (not started)')"
for f in $(ls -t data/cool_*.dat 2>/dev/null | head -16); do
  g=$(echo $f | sed 's/cool_/glass_/;s/\.dat$/.data/'); [ -s "$g" ] && continue
  printf "  %-34s T = %s\n" "$(basename $f .dat)" "$(tail -1 $f | awk '{printf "%.3f", $2}')"
done
