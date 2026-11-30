#!/bin/bash
cd "$(dirname "$0")"
echo "bulk:  $(ls data/glass_m*_r3e-4.data 2>/dev/null | wc -l)/16"
echo "rough: $(ls data/glass_h6_s*_e0.78_r3e-4.data 2>/dev/null | wc -l)/24"
echo "free:  $(ls data/glass_h6_s*_r3e-4.data 2>/dev/null | grep -vc e0.78)/24"
echo "lmp running: $(pgrep -c -x lmp)    errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
for f in $(ls -t logs/log.* 2>/dev/null | head -3); do echo "  $f: $(grep -E '^ +[0-9]+ ' $f | tail -1 | awk '{print "step",$1,"T",$2}')"; done
