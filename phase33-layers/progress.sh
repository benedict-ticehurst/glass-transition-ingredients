#!/bin/bash
cd "$(dirname "$0")"
for h in h20 h10 h6; do
  echo "$h: rough $(ls data/atoms_${h}_s*_e0.78*.gz 2>/dev/null | wc -l)   free $(ls data/atoms_${h}_s*.txt.gz 2>/dev/null | grep -v _e0 | wc -l)"
done
echo "total done $(ls data/atoms_*.gz 2>/dev/null | wc -l)/90   lmp running: $(pgrep -c -x lmp)   errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
for f in $(ls -t logs/log.* 2>/dev/null | head -3); do echo "  $f: $(grep -E '^ +[0-9]+ ' $f | tail -1 | awk '{print "step",$1,"T",$2}')"; done
