#!/bin/bash
# Phase 39 progress
cd "$(dirname "$0")"
for t in $(for s in $(seq 1 8); do echo N1000_s$s N50_s$s; done); do
  a=data/anneal_${t}_e0.78_a0.52_t10000.dat; st="not started"
  [ -f logs/log.ann_$t ] && st="cooling to Ta"
  [ -f $a ] && st="anneal $(awk '!/^#/{s=$1} END{print s}' $a) steps (of ~$((100000+96000+2000000)))"
  [ -s data/glass_${t}_e0.78_a0.52_t10000.data ] && st="anneal done"
  [ -s data/glass_cyc_${t}_ann.data ] && st="anneal + cycle done"
  echo "$t: $st; ref cycle $([ -s data/glass_cyc_${t}_ref.data ] && echo done || echo pending)"
done
echo "lmp running: $(pgrep -c -x lmp)   errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
