#!/bin/bash
cd "$(dirname "$0")"; cat logs/run_desorb45.out 2>/dev/null; echo "running lmp: $(pgrep -c -x lmp)"
echo "glasses: $(ls data/glass_*.data 2>/dev/null | wc -l) / 64; heating runs: $(ls data/heat_*.dat 2>/dev/null | wc -l) / 256; residence runs: $(ls data/res_*.gz 2>/dev/null | wc -l) / 72"
