#!/bin/bash
# Phase 19 progress (one snapshot; for a live view: watch -n 30 ./progress.sh)
cd "$(dirname "$0")"
cnt() { cat "$1" 2>/dev/null | grep -vc "^#"; }
st() { tail -n 200 "$1" 2>/dev/null | awk '$1 ~ /^[0-9]+$/ && NF >= 5 {s=$1} END{print s+0}'; }
echo "== Stage 1: equilibration (6.04M steps incl. push-off; 60000 tau) =="
for f in logs/log.equil_*; do [ -e "$f" ] || continue; k=${f#logs/log.equil_}
  if [ $k = N200 ] && [ -s data/equil_N200.data ] || [ -s data/equil_$k.data ]; then printf "  %-8s DONE\n" $k
  else printf "  %-8s step %8d / 6000000\n" $k $(st $f); fi
done
echo "== Stage 2: production =="
for f in logs/log.ann_e* logs/log.ref_e* logs/log.free_s* logs/log.bulkuni_s*; do
  [ -e "$f" ] || continue; k=${f#logs/log.}
  case $k in
    free_s*) s=${k#free_s}; stage="cool $(cnt data/cool_free_h20_s${s}_r1e-3.dat)/80"; [ -s data/glass_free_h20_s${s}_r1e-3.data ] && stage=DONE ;;
    bulkuni_s*) s=${k#bulkuni_s}; stage="cool $(cnt data/cool_bulkuni_s$s.dat)/80"; [ -s data/glass_bulkuni_s$s.data ] && stage=DONE ;;
    *) kind=${k%%_*}; e=${k#*_e}; e=${e%_s*}; s=${k##*_s}
       if [ $kind = ann ]; then o=rough_h20_s${s}_e${e}_r1e-3_a0.52_t4000
         stage="cool1 $(cnt data/cool_${o}_1.dat)/48  anneal $(cnt data/anneal_${o}.dat)/200  cool2 $(cnt data/cool_${o}_2.dat)/32"
       else o=rough_h20_s${s}_e${e}_r1e-3; stage="cool $(cnt data/cool_${o}.dat)/80"; fi
       c=cyc_e${e}_s${s}_${kind}_Tr0.80
       [ -f data/cool_${c}_h.dat ] && stage="cycle: heat $(cnt data/cool_${c}_h.dat)/60  cool $(cnt data/cool_${c}_c.dat)/60"
       [ -s data/glass_$c.data ] && stage=DONE ;;
  esac
  printf "  %-16s %s\n" "$k" "$stage"
done
echo "chains done: $(ls data/glass_cyc_* 2>/dev/null | wc -l)/24   free: $(ls data/glass_free_* 2>/dev/null | wc -l)/6   bulk: $(ls data/glass_bulkuni_* 2>/dev/null | wc -l)/6   lmp running: $(pgrep -c lmp)"
