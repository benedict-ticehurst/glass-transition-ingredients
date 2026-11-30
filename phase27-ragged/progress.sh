#!/bin/bash
cd "$(dirname "$0")"
echo "cooled: under $(ls data/glass_h9.5_s*_m3050.data 2>/dev/null | wc -l) / 48, plain $(ls data/glass_h4_s*.data 2>/dev/null | wc -l) / 48, bulk $(ls data/glass_bulkuni_s*.data 2>/dev/null | wc -l) / 18"
echo "lmp running: $(pgrep -x lmp | wc -l)    errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
for f in $(ls -t data/cool_*.dat 2>/dev/null | head -16); do
  g=$(echo $f | sed 's/cool_/glass_/;s/\.dat$/.data/'); [ -s "$g" ] && continue
  printf "  %-34s T = %s\n" "$(basename $f .dat)" "$(tail -1 $f | awk '{printf "%.3f", $2}')"
done
