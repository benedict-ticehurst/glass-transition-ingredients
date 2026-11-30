#!/bin/bash
# Live progress for Phase 4. Usage: ./progress.sh  (Ctrl-C to quit)
cd "$(dirname "$0")"
watch -n 15 '
printf "%-16s %-12s %s\n" RUN STAGE DETAIL
for log in logs/log.*; do
  tag=${log#logs/log.}
  nb=$(ls dumps/${tag}_b*.lammpstrj 2>/dev/null | wc -l)
  if [ -s data/final_$tag.data ]; then st=done; det=""
  elif [ $nb -gt 0 ]; then st=production; det="block $nb/4"
  else st=equilibrating; det="step $(grep -E "^ +[0-9]+ +[0-9.]+ " $log | tail -1 | awk "{print \$1}")"; fi
  printf "%-16s %-12s %s\n" $tag $st "$det"
done
echo; echo "lmp processes: $(pgrep -c -x lmp)"'
