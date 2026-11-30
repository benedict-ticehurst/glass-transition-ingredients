#!/bin/bash
cd "$(dirname "$0")"
echo "h20 T 0.37: rough $(ls data/final_rough_h20_s*_T0.37.data 2>/dev/null | wc -l)/6   free $(ls data/final_free_h20_s*_T0.37.data 2>/dev/null | wc -l)/6"
for T in 0.37 0.40 0.43 0.46 0.49 0.53; do echo "h6  T $T: rough $(ls data/final_rough_h6_s*_T$T.data 2>/dev/null | wc -l)/12   free $(ls data/final_free_h6_s*_T$T.data 2>/dev/null | wc -l)/$([ $T = 0.53 ] && echo 0 || echo 12)"; done
echo "done $(ls data/final_*.data 2>/dev/null | wc -l)/144   lmp running: $(pgrep -c -x lmp)   errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
for f in $(ls -t logs/log.* 2>/dev/null | head -3); do echo "  $f: $(grep -aE '^ +[0-9]+ ' $f | tail -1 | awk '{print "step",$1,"T",$2}')"; done
