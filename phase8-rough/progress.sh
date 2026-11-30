#!/bin/bash
# Live progress of Phase 8 (Ctrl-C to quit). One-shot: ./progress.sh --once
cd "$(dirname "$0")"
show() {
  printf "%-26s %-12s\n" RUN STAGE
  for log in logs/log.h*; do
    tag=${log#logs/log.}
    if [[ $tag == *_T* ]]; then           # layer job
      nb=$(ls dumps/${tag}_b*.lammpstrj 2>/dev/null | wc -l)
      if [ -s data/final_$tag.data ]; then st=done; elif [ $nb -gt 0 ]; then st="block $nb/4"; else st="relax/equil"; fi
    else                                  # cooling job
      n=$(grep -vc "^#" data/cool_$tag.dat 2>/dev/null); n=${n:-0}
      if [ -s data/glass_$tag.data ]; then st=done; elif [ $n -gt 0 ]; then st="cool $n/80"; else st=relaxing; fi
    fi
    printf "%-26s %-12s\n" $tag "$st"
  done
  echo; echo "layers done: $(ls data/final_* 2>/dev/null | wc -l)/8   cooling done: $(ls data/glass_* 2>/dev/null | wc -l)/18   lmp running: $(pgrep -c -x lmp)"
}
if [ "$1" = "--once" ]; then show; else watch -n 15 "$0" --once; fi
