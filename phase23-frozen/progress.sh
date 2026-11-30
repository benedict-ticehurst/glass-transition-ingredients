#!/bin/bash
# Phase 23 progress (one snapshot; live: cd ~/md-project/06-thin-films/phase23-frozen && watch -n 30 ./progress.sh)
cd "$(dirname "$0")"
cnt() { cat "$1" 2>/dev/null | grep -vc "^#"; }
for f in logs/log.equil_*; do [ -e "$f" ] || continue; t=${f#logs/log.equil_}; [ -s data/equil_$t.data ] && continue
  st=$(grep -E "^ +[0-9]+ " $f | tail -1 | awk '{print $1}'); printf "  %-16s equilibrating: step %s / 500000\n" "$t" "${st:-0}"; done
for f in logs/log.h10_*; do [ -e "$f" ] || continue; o=${f#logs/log.}; [ -s data/glass_$o.data ] && continue
  if [ -f data/cool_$o.dat ]; then n=$(cnt data/cool_$o.dat); T=$(grep -v "^#" data/cool_$o.dat | tail -1 | awk '{printf "%.2f", $2}')
    printf "  %-16s cooling: %2d/80 windows (T = %s)   %s\n" "$o" "$n" "$T" "$(grep -h '^PHASE23' $f | sed 's/.*: frozen/frozen/')"
  else printf "  %-16s relax at T = 1\n" "$o"; fi
done
n() { ls data/glass_h10_*_d$1.data 2>/dev/null | wc -l; }
echo
echo "films equilibrated: $(ls data/equil_h10_* 2>/dev/null | wc -l)/6 new   cooled: d0 $(n 0)/12  d1.35 $(n 1.35)/12  d2.5 $(n 2.5)/12  d4.0 $(n 4.0)/12   lmp running: $(pgrep -c -x lmp)"
