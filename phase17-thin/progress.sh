#!/bin/bash
# Phase 17 progress (one snapshot; live: watch -n 30 ./progress.sh)
cd "$(dirname "$0")"
P3=../phase03-films/data
echo "stage 1 films: h8 glass $(ls $P3/glass_h8_s*.data 2>/dev/null | wc -l)/6, h6 glass $(ls $P3/glass_h6_s*.data 2>/dev/null | wc -l)/6"
for f in $P3/cool_h8_s*.dat $P3/cool_h6_s[456].dat; do
  [ -e "$f" ] || continue; g=${f/cool_/glass_}; [ -s ${g%.dat}.data ] && continue
  printf "  running %-22s cooling window %2s/80\n" "$(basename $f .dat)" "$(grep -vc '^#' $f)"
done
echo "stage 2 rough substrate: $(ls data/glass_*.data 2>/dev/null | wc -l)/33 done"
for f in data/cool_*.dat; do
  [ -e "$f" ] || continue; g=${f/cool_/glass_}; [ -s ${g%.dat}.data ] && continue
  printf "  running %-24s cooling window %2s/80\n" "$(basename $f .dat | sed 's/^cool_//')" "$(grep -vc '^#' $f)"
done
echo "lmp running: $(pgrep -c lmp)"
