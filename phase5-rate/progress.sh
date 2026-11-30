#!/bin/bash
# Live progress for Phase 5. Usage: ./progress.sh  (Ctrl-C to quit)
cd "$(dirname "$0")"
watch -n 15 '
printf "%-20s %-9s %-24s %s\n" RUN STAGE PROGRESS DETAIL
for log in logs/log.*; do
  tag=${log#logs/log.}; dat=data/cool_${tag}.dat
  n=$(grep -vc "^#" $dat 2>/dev/null); n=${n:-0}
  if [ -s data/glass_${tag}.data ]; then st=done; pct=100
  elif [ $n -gt 0 ]; then st=cooling; pct=$((100*n/80))
  else st=relaxing; pct=0; fi
  bar=$(printf "%*s" $((pct/5)) "" | tr " " "#")
  printf "%-20s %-9s [%-20s]%3d%%  window %d/80\n" $tag $st "$bar" $pct $n
done
echo; echo "lmp processes: $(pgrep -c -x lmp)"'
