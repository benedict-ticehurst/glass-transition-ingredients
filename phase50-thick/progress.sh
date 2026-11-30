#!/bin/bash
cd "$(dirname "$0")"; cat logs/run_thick50.out 2>/dev/null; echo "running lmp: $(pgrep -c -x lmp)"
printf "equilibrated: h80 %d/6  h40 %d/8\n" $(ls data/equil_h80_*.data 2>/dev/null | wc -l) $(ls data/equil_h40_*.data 2>/dev/null | wc -l)
for H in h10 h20 h40 h80; do printf "%-4s q 1e-3: %2d   q 1e-4: %2d\n" $H $(ls data/glass_${H}_*_r1e-3.data 2>/dev/null | wc -l) $(ls data/glass_${H}_*_r1e-4.data 2>/dev/null | wc -l); done
echo "(targets: h10 -/12, h20 12/12, h40 8/8, h80 6/6)"
grep -l ERROR logs/log.* 2>/dev/null | head
