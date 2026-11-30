#!/bin/bash
# Live progress of Phase 6 runs (Ctrl-C to quit). One-shot: ./progress.sh --once
cd "$(dirname "$0")"
show() {
  printf "%-26s %-9s %-24s\n" RUN STAGE PROGRESS
  for log in logs/log.h*; do
    out=${log#logs/log.}; dat=data/cool_${out}.dat
    n=$(grep -vc "^#" $dat 2>/dev/null); n=${n:-0}
    if [ -s data/glass_${out}.data ]; then st=done; pct=100
    elif [ $n -gt 0 ]; then st=cooling; pct=$((100*n/80))
    else st=relaxing; pct=0; fi
    bar=$(printf "%*s" $((pct/5)) "" | tr " " "#")
    printf "%-26s %-9s [%-20s]%3d%%\n" $out $st "$bar" $pct
  done
  echo; echo "done: $(ls data/glass_* 2>/dev/null | wc -l)   lmp running: $(pgrep -c -x lmp)"
}
if [ "$1" = "--once" ]; then show; else watch -n 15 "$0" --once; fi
