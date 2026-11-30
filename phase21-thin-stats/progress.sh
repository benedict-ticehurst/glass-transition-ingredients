#!/bin/bash
# Phase 21 progress (one snapshot; for a live view: watch -n 30 ./progress.sh)
cd "$(dirname "$0")"
cnt() { cat "$1" 2>/dev/null | grep -vc "^#"; }
ne=$(ls data/equil_h6_* 2>/dev/null | wc -l)
echo "Stage 1 films equilibrated: $ne/24"
for f in logs/log.equil_h6_*; do [ -e "$f" ] || continue; t=${f#logs/log.equil_}; [ -s data/equil_$t.data ] && continue
  st=$(tail -n 50 $f | awk '$1 ~ /^[0-9]+$/ && NF >= 5 {s=$1} END{print s+0}'); printf "  equil %-7s step %6d / 500000\n" $t $st; done
echo "Stage 2 cooling runs (80 windows each), running ones:"
for f in logs/log.site_* logs/log.rough_* logs/log.free_* logs/log.bulkuni_*; do [ -e "$f" ] || continue; k=${f#logs/log.}
  case $k in
    site_*) t=${k#site_}; e=${t#*_es}; t=${t%_es*}; o=data/cool_site_${t}_es${e}_r1e-3.dat; g=data/glass_site_${t}_es${e}_r1e-3.data ;;
    rough_*) t=${k#rough_}; o=data/cool_${t}_e0.78_r1e-3.dat; g=data/glass_${t}_e0.78_r1e-3.data ;;
    free_*) t=${k#free_}; o=data/cool_$t.dat; g=data/glass_$t.data ;;
    bulkuni_*) o=data/cool_$k.dat; g=data/glass_$k.data ;;
  esac
  [ -s $g ] || printf "  %-18s %2d/80\n" $k $(cnt $o)
done
echo "done: sites ε6 $(ls data/glass_site_*es6.0* 2>/dev/null | wc -l)/24  sites ε3 $(ls data/glass_site_*es3.0* 2>/dev/null | wc -l)/24  plain $(ls data/glass_h6_*_e0.78_* 2>/dev/null | wc -l)/24  free $(ls data/glass_h6_s?.data data/glass_h6_s??.data 2>/dev/null | wc -l)/24  bulk $(ls data/glass_bulkuni_* 2>/dev/null | wc -l)/12   lmp running: $(pgrep -c lmp)"
