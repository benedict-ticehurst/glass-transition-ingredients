#!/bin/bash
# Phase 49 progress: finished runs of each part, and running LAMMPS processes.
cd "$(dirname "$0")"
a=$(ls data/final_a_h6_w*.data 2>/dev/null | wc -l); e=$(ls data/glass_h*_w*_r1e-3.data 2>/dev/null | wc -l)
echo "$(date +%H:%M)  alpha $a/126  coolings $e/108  running $(pgrep -c -x lmp)"; tail -n 2 logs/run_smooth49.out 2>/dev/null
