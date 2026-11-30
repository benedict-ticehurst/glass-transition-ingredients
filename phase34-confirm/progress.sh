#!/bin/bash
cd "$(dirname "$0")"
echo "h20 equilibrated: $(ls data/equil_h20_s*.data 2>/dev/null | wc -l)/12"
for h in h20 h6; do echo "$h cooled: rough $(ls data/atoms_${h}_s*_e0.78*.gz 2>/dev/null | wc -l)   free $(ls data/atoms_${h}_s*.txt.gz 2>/dev/null | grep -v _e0 | wc -l)   (of $([ $h = h20 ] && echo 12 || echo 24))"; done
echo "lmp running: $(pgrep -c -x lmp)   errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
for f in $(ls -t logs/log.* 2>/dev/null | head -3); do echo "  $f: $(grep -E '^ +[0-9]+ ' $f | tail -1 | awk '{print "step",$1,"T",$2}')"; done
