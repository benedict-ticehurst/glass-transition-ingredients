#!/bin/bash
cd "$(dirname "$0")"
echo "melts built:  $(ls data/melt_m*.data 2>/dev/null | wc -l)/16"
echo "equilibrated: $(ls data/equil_m*.data 2>/dev/null | wc -l)/16"
echo "cooled:       $(ls data/glass_m*_v*.data 2>/dev/null | wc -l)/32"
echo "lmp running:  $(pgrep -c -x lmp)    errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
for f in $(ls -t logs/log.* 2>/dev/null | head -3); do echo "  $f: $(grep -E '^ +[0-9]+ ' $f | tail -1 | awk '{print "step",$1,"T",$2}')"; done
