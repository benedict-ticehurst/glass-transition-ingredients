#!/bin/bash
cd "$(dirname "$0")"
for m in 1 2 3 4; do
  k=$(ls data/snap_m${m}_*.data 2>/dev/null | sed 's/.*_\([0-9]*\)\.data/\1/' | sort -n | tail -1)
  s=$(grep -aE '^ +[0-9]+ ' logs/log.equil_m$m 2>/dev/null | tail -1 | awk '{print "step",$1,"T",$2,"swaps(seg)",$6}')
  echo "melt m$m: snapshot ${k:--}/8   $s"
done
echo "coolings done: $(ls data/glass_N1000_*.data 2>/dev/null | wc -l)/8"
for f in $(ls -t logs/log.cool_* 2>/dev/null | head -2); do echo "  $f: $(grep -aE '^ +[0-9]+ ' $f | tail -1 | awk '{print "step",$1,"T",$2}')"; done
echo "lmp running: $(pgrep -c -x lmp)   errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
tail -2 logs/run_long37.out 2>/dev/null
