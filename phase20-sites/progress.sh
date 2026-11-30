#!/bin/bash
# Phase 20 progress (one snapshot; for a live view: watch -n 30 ./progress.sh)
cd "$(dirname "$0")"
cnt() { cat "$1" 2>/dev/null | grep -vc "^#"; }
for f in logs/log.ann_es* logs/log.ref_es* logs/log.h6_es*; do
  [ -e "$f" ] || continue; k=${f#logs/log.}; kind=${k%%_*}; e=${k#*_es}; e=${e%_s*}; s=${k##*_s}
  case $kind in
    ann) o=site_h20_s${s}_es${e}_r1e-3_a0.52_t4000
         stage="cool1 $(cnt data/cool_${o}_1.dat)/48  anneal $(cnt data/anneal_${o}.dat)/200  cool2 $(cnt data/cool_${o}_2.dat)/32" ;;
    ref) o=site_h20_s${s}_es${e}_r1e-3; stage="cool $(cnt data/cool_${o}.dat)/80" ;;
    h6)  o=site_h6_s${s}_es${e}_r1e-3; stage="cool $(cnt data/cool_${o}.dat)/80"; [ -s data/glass_$o.data ] && stage=DONE ;;
  esac
  if [ $kind != h6 ]; then c=cyc_es${e}_s${s}_${kind}_Tr0.80
    [ -f data/cool_${c}_h.dat ] && stage="cycle: heat $(cnt data/cool_${c}_h.dat)/60  cool $(cnt data/cool_${c}_c.dat)/60"
    [ -s data/glass_$c.data ] && stage=DONE; fi
  printf "  %-14s %s\n" "$k" "$stage"
done
echo "h20 chains done: $(ls data/glass_cyc_* 2>/dev/null | wc -l)/24   h6 done: $(ls data/glass_site_h6_* 2>/dev/null | wc -l)/12   lmp running: $(pgrep -c lmp)"
