#!/bin/bash
# Phase 22 progress (one snapshot; live: cd ~/md-project/06-thin-films/phase22-graft && watch -n 30 ./progress.sh)
cd "$(dirname "$0")"
cnt() { cat "$1" 2>/dev/null | grep -vc "^#"; }
last() { grep -v "^#" "$1" 2>/dev/null | tail -1 | awk '{print $NF}'; }
printf "  %-24s %-48s %s\n" run stage grafts
for f in logs/log.h6_*; do
  [ -e "$f" ] || continue; l=${f#logs/log.}
  [ -s data/glass_$l.data ] && continue
  st="relax (T = 1)"; g=$(grep -E "^ +[0-9]+ +[0-9.]+ " $f | tail -1 | awk '{print $7}')
  [ -f data/cool_${l}_1.dat ] && st="cooling 1.0 -> 0.52: $(cnt data/cool_${l}_1.dat)/48 windows" && g=$(last data/cool_${l}_1.dat)
  [ -f data/anneal_${l}.dat ] && [ "$(cnt data/anneal_${l}.dat)" -gt 0 ] && st="anneal at 0.52: $(cnt data/anneal_${l}.dat)/200 x 20 tau" && g=$(last data/anneal_${l}.dat)
  [ -f data/cool_${l}_2.dat ] && st="cooling 0.52 -> 0.2: $(cnt data/cool_${l}_2.dat)/32 windows" && g=$(last data/cool_${l}_2.dat)
  printf "  %-24s %-48s %s\n" "$l" "$st" "$g"
done
for f in logs/log.cyc_*; do
  [ -e "$f" ] || continue; l=${f#logs/log.}; [ -s data/glass_$l.data ] && continue
  printf "  %-24s %s\n" "$l" "reheat 0.2 -> 0.8: $(cnt data/cool_${l}_h.dat)/60   cool 0.8 -> 0.2: $(cnt data/cool_${l}_c.dat)/60"
done
n() { ls data/glass_h6_*$1.data 2>/dev/null | wc -l; }
echo
echo "finished: slow_ann $(n slow3e-4_ann)/30   slow_ref $(n slow3e-4_ref)/30   g256 $(n g256_fast)/30   g64 $(n g64_fast)/30   (total $(ls data/glass_h6_*{fast,3e-4_*}.data 2>/dev/null | wc -l)/120)   lmp running: $(pgrep -c -x lmp)"
echo "post-hoc reheat cycles (grafting off): $(ls data/glass_cyc_* 2>/dev/null | wc -l)/60"
