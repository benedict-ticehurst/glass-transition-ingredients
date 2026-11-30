#!/bin/bash
# Live progress of Phase 9 (Ctrl-C to quit). One-shot: ./progress.sh --once
cd "$(dirname "$0")"
show() {
  printf "%-24s %-12s\n" RUN STAGE
  for log in logs/log.h*; do
    tag=${log#logs/log.}
    n=$(grep -vc "^#" data/cool_$tag.dat 2>/dev/null); n=${n:-0}
    if [ -s data/glass_$tag.data ]; then st=done; elif [ $n -gt 0 ]; then st="cool $n/80"; else st=relaxing; fi
    printf "%-24s %-12s\n" $tag "$st"
  done
  ls logs/log.h* >/dev/null 2>&1 || echo "(waiting for Phase 8 cooling runs to finish before starting)"
  echo; echo "done: $(ls data/glass_* 2>/dev/null | wc -l)/30   lmp running (all phases): $(pgrep -c -x lmp)"
}
if [ "$1" = "--once" ]; then show; else watch -n 15 "$0" --once; fi
