#!/bin/bash
# Live progress of Phase 10 (Ctrl-C to quit). One-shot: ./progress.sh --once
cd "$(dirname "$0")"
show() {
  printf "%-28s %-12s %s\n" RUN STAGE "DUMP FRAMES"
  for log in logs/log.*; do
    tag=${log#logs/log.}
    dat=$(ls data/cool_${tag}*_r1e-3.dat 2>/dev/null | head -1); glass=$(ls data/glass_${tag}*.data 2>/dev/null | head -1)
    n=$(grep -vc "^#" "$dat" 2>/dev/null); n=${n:-0}
    fr=$(grep -c TIMESTEP dumps/z_${tag}*.lammpstrj 2>/dev/null | awk -F: '{print $NF}'); fr=${fr:-0}
    if [ -n "$glass" ]; then st=done; elif [ $n -gt 0 ]; then st="cool $n/80"; else st=relaxing; fi
    printf "%-28s %-12s %s\n" $tag "$st" "$fr"
  done
  echo; echo "done: $(ls data/glass_* 2>/dev/null | wc -l)/12   lmp running (all phases): $(pgrep -c -x lmp)"
}
if [ "$1" = "--once" ]; then show; else watch -n 15 "$0" --once; fi
