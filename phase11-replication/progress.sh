#!/bin/bash
# Live progress of Phase 11 (Ctrl-C to quit). One-shot: ./progress.sh --once
cd "$(dirname "$0")"
show() {
  echo "Stage 1 (equilibration, ../phase03-films):"
  for s in 4 5 6 7 8 9; do
    t=h20_s$s; log=../phase03-films/logs/log.equil_$t
    if [ -s ../phase03-films/data/equil_$t.data ]; then st=done
    elif [ -f $log ]; then st="step $(grep -E '^ +[0-9]+ +[0-9.]+ ' $log | tail -1 | awk '{print $1}')"; else st=waiting; fi
    printf "  %-10s %s\n" $t "$st"
  done
  echo "Stage 2 (cooling, ../phase10-local-tg): $(ls ../phase10-local-tg/data/glass_*_h20_s[4-9]_* 2>/dev/null | wc -l)/24 done"
  echo "lmp running: $(pgrep -c -x lmp)"
}
if [ "$1" = "--once" ]; then show; else watch -n 15 "$0" --once; fi
