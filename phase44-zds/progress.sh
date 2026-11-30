#!/bin/bash
cd "$(dirname "$0")"; cat logs/run_zds44.out; echo "running lmp: $(pgrep -c -x lmp)"
echo "tau_alpha runs: $(ls data/final_a_*.data 2>/dev/null | wc -l) / 210"; echo "energy coolings: $(ls data/glass_*_r1e-3.data 2>/dev/null | wc -l) / 180"
