#!/bin/bash
# Live progress of Phase 7 runs (Ctrl-C to quit). One-shot: ./progress.sh --once
cd "$(dirname "$0")"
show() {
  printf "%-22s %-12s %s\n" RUN STAGE "LAST STEP"
  for log in logs/log.h*; do
    tag=${log#logs/log.}
    nb=$(ls dumps/${tag}_b*.lammpstrj 2>/dev/null | wc -l)
    if [ -s data/final_$tag.data ]; then st=done
    elif [ $nb -gt 0 ]; then st="block $nb/4"
    else st="relax/equil"; fi
    step=$(grep -E "^ +[0-9]+ +[0-9.]+ " $log | tail -1 | awk '{print $1}')
    printf "%-22s %-12s %s\n" $tag "$st" "$step"
  done
  echo; echo "done: $(ls data/final_* 2>/dev/null | wc -l)/8   lmp running: $(pgrep -c -x lmp)"
}
if [ "$1" = "--once" ]; then show; else watch -n 15 "$0" --once; fi
