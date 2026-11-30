#!/bin/bash
# Phase 24 progress: per run, stage (relax/cool/hold/block k of n) and last thermo step.
cd "$(dirname "$0")"
printf "%-26s %-14s %s\n" run stage "last step"
for f in logs/log.h20_*; do [ -e "$f" ] || continue
  r=${f#logs/log.}; nb=$(grep "log logs/log.$r " cmds.txt | grep -o "nblk [0-9]*" | cut -d" " -f2)
  nrun=$(grep -c "^Loop time" "$f")
  case $nrun in 0) st=relax;; 1) st=cool;; 2) st=hold;; *) st="block $((nrun-2))/${nb:-?}";; esac
  grep -q "^Total wall time" "$f" && st=DONE
  grep -q ERROR "$f" && st=ERROR
  last=$(grep -E '^ +[0-9]+ ' "$f" | tail -1 | awk '{print $1}')
  printf "%-26s %-14s %s\n" "$r" "$st" "$last"
done
echo; echo "done $(grep -l '^Total wall time' logs/log.h20_* 2>/dev/null | wc -l) / $(wc -l < cmds.txt 2>/dev/null)   lmp running: $(pgrep -c -x lmp)"
