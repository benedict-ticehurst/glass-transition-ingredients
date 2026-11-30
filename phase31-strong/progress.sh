#!/bin/bash
cd "$(dirname "$0")"
echo "eps 2.0: $(ls data/glass_h6_s*_e2.0_r1e-3.data 2>/dev/null | wc -l)/30"
echo "eps 1.3: $(ls data/glass_h6_s*_e1.3_r1e-3.data 2>/dev/null | wc -l)/30"
echo "lmp running: $(pgrep -c -x lmp)    errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
for f in $(ls -t logs/log.* 2>/dev/null | head -3); do echo "  $f: $(grep -E '^ +[0-9]+ ' $f | tail -1 | awk '{print "step",$1,"T",$2}')"; done
