#!/bin/bash
# Phase 38 progress
cd "$(dirname "$0")"
for s in $(seq 1 8); do
  f=logs/log.equil_s$s; [ -f $f ] || { echo "film s$s: not started"; continue; }
  k=$(ls data/snap_s${s}_*.data 2>/dev/null | wc -l); k=$((k>0 ? k-1 : 0))
  echo "film s$s: snapshot $k/8   $(grep -E '^\s+[0-9]+ ' $f | tail -1 | awk '{print "step", $1, "T", $2, "swaps(seg)", $6}')"
done
echo "coolings done: $(ls data/glass_s*.data 2>/dev/null | wc -l)/16"
echo "lmp running: $(pgrep -c -x lmp)   errors: $(grep -l ERROR logs/log.* 2>/dev/null | wc -l)"
