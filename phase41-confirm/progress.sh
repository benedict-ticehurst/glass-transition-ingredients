#!/bin/bash
cd "$(dirname "$0")"
tail -n 2 logs/run_confirm41.out 2>/dev/null
echo "A box 60σ coolings:  $(ls data/glass_L60_*_e1.3_r1e-3.data 2>/dev/null | wc -l)/16   (equils $(ls data/equil_L60_*.data 2>/dev/null | wc -l)/16)"
echo "D motion runs:       $(ls data/final_rough_*.data 2>/dev/null | wc -l)/72"
echo "B rate q 3e-4:       $(ls data/glass_h*_e1.3_r3e-4.data 2>/dev/null | wc -l)/24"
echo "C eps 2.0:           $(ls data/glass_h*_e2.0_r1e-3.data 2>/dev/null | wc -l)/48"
echo "lmp running: $(pgrep -c -x lmp)   errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
