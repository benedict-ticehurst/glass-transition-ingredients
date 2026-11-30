#!/bin/bash
cd "$(dirname "$0")"; cat logs/run_rate43.out; echo "running lmp: $(pgrep -c -x lmp)"
for R in 1e-4 3e-4 1e-3 3e-3; do printf "q %s: %3d / 60 done\n" $R $(ls data/glass_*_r$R.data 2>/dev/null | wc -l); done
