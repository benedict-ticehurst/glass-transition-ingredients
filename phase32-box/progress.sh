#!/bin/bash
cd "$(dirname "$0")"
echo "equilibrated: h6 $(ls data/equil_L60_h6_s*.data 2>/dev/null | wc -l)/8   h4 $(ls data/equil_L60_h4_s*.data 2>/dev/null | wc -l)/12"
echo "cooled rough: h6 $(ls data/glass_L60_h6_s*_e0.78_r1e-3.data 2>/dev/null | wc -l)/8   h4 $(ls data/glass_L60_h4_s*_e0.78_r1e-3.data 2>/dev/null | wc -l)/12"
echo "cooled free:  h6 $(ls data/glass_L60_h6_s*.data 2>/dev/null | grep -vc e0.78)/8"
echo "lmp running: $(pgrep -c -x lmp)    errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
for f in $(ls -t logs/log.* 2>/dev/null | head -3); do echo "  $f: $(grep -E '^ +[0-9]+ ' $f | tail -1 | awk '{print "step",$1,"T",$2}')"; done
