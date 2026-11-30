#!/bin/bash
# Live progress of Phase 13 (Ctrl-C to quit). One-shot: ./progress.sh --once
cd "$(dirname "$0")"
show() {
  printf "%-32s %s\n" RUN STAGE
  for log in logs/log.*; do
    [ -e "$log" ] || continue
    tag=${log#logs/log.}
    n=$(grep -c "^[0-9]* [0-9]* [0-9]*$" data/prof_${tag}.dat 2>/dev/null); n=${n:-0}
    if [ -s data/glass_${tag}.data ]; then st=done; elif [ $n -gt 0 ]; then st="cool $((n-1))/80"; else st=relaxing; fi
    printf "%-32s %s\n" $tag "$st"
  done
  echo; echo "done: $(ls data/glass_* 2>/dev/null | wc -l)/24   lmp running (all phases): $(pgrep -c -x lmp)"
}
if [ "$1" = "--once" ]; then show; else watch -n 15 "$0" --once; fi
