#!/bin/bash
# Live progress of Phase 12 (Ctrl-C to quit). One-shot: ./progress.sh --once
cd "$(dirname "$0")"
show() {
  printf "%-30s %-12s %s\n" RUN STAGE "DUMP FRAMES"
  for log in logs/log.*; do
    tag=${log#logs/log.}
    n=$(grep -vc "^#" data/cool_${tag}.dat 2>/dev/null); n=${n:-0}
    fr=$(grep -c TIMESTEP dumps/z_${tag}.lammpstrj 2>/dev/null); fr=${fr:-0}
    if [ -s data/glass_${tag}.data ]; then st=done; elif [ $n -gt 0 ]; then st="cool $n/80"; else st=relaxing; fi
    printf "%-30s %-12s %s\n" $tag "$st" "$fr"
  done
  echo; echo "done: $(ls data/glass_* 2>/dev/null | wc -l)/24   lmp running (all phases): $(pgrep -c -x lmp)"
}
if [ "$1" = "--once" ]; then show; else watch -n 15 "$0" --once; fi
