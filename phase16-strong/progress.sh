#!/bin/bash
# Phase 16 progress (one snapshot; for a live view: watch -n 30 ./progress.sh)
cd "$(dirname "$0")"
cnt() { cat "$1" 2>/dev/null | grep -vc "^#"; }
for f in logs/log.ann_e* logs/log.ref_e*; do
  [ -e "$f" ] || continue; k=${f#logs/log.}; kind=${k%%_*}; e=${k#*_e}; e=${e%_s*}; s=${k##*_s}
  if [ $kind = ann ]; then o=rough_h20_s${s}_e${e}_r1e-3_a0.52_t4000
    stage="cool1 $(cnt data/cool_${o}_1.dat)/48  anneal $(cnt data/anneal_${o}.dat)/200  cool2 $(cnt data/cool_${o}_2.dat)/32"
  else o=rough_h20_s${s}_e${e}_r1e-3; stage="cool $(cnt data/cool_${o}.dat)/80"; fi
  c=cyc_e${e}_s${s}_${kind}_Tr0.80
  [ -f data/cool_${c}_h.dat ] && stage="cycle: heat $(cnt data/cool_${c}_h.dat)/60  cool $(cnt data/cool_${c}_c.dat)/60"
  [ -s data/glass_$c.data ] && stage="DONE"
  [ $e = 0.78 ] && [ -s data/glass_${o}.data ] && stage="DONE"
  printf "%-16s %s\n" "$k" "$stage"
done
echo "chains done: $(ls data/glass_cyc_* 2>/dev/null | wc -l)/24 (+ eps 0.78 anneals: $(ls data/glass_rough_*e0.78*.data 2>/dev/null | wc -l)/3)   lmp running: $(pgrep -c lmp)"
