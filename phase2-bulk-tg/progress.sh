#!/bin/bash
# Live progress for Phase 2 runs. Usage: ./progress.sh   (Ctrl-C to quit)
# Stage 1 "relaxing": 50,000 steps at T = 1 (progress from the log)
# Stage 2 "cooling" : 80 windows from T = 1.0 to 0.2 (progress from the data file)
cd "$(dirname "$0")"
watch -n 10 '
printf "%-18s %-9s %-7s %-24s %s\n" RUN STAGE T_now PROGRESS DETAIL
for log in logs/log.N*; do
  tag=${log#logs/log.}; dat=data/cool_${tag}.dat
  n=$(grep -vc "^#" $dat 2>/dev/null); n=${n:-0}
  step=$(grep -E "^ +[0-9]+ +[0-9.]+ " $log | tail -1 | awk "{print \$1}")
  T=$(grep -E "^ +[0-9]+ +[0-9.]+ " $log | tail -1 | awk "{printf \"%.3f\", \$2}")
  if [ -s data/glass_${tag}.data ]; then stage=done; pct=100; detail="finished"
  elif [ $n -gt 0 ]; then stage=cooling; pct=$((100*n/80)); detail="window $n/80"
  else stage=relaxing; pct=$((100*${step:-0}/50000)); detail="step ${step:-0}/50000"; fi
  bar=$(printf "%*s" $((pct/5)) "" | tr " " "#")
  printf "%-18s %-9s %-7s [%-20s]%3d%%  %s\n" $tag $stage "${T:--}" "$bar" $pct "$detail"
done
echo; echo "lmp processes: $(pgrep -c -x lmp)   (9 Phase 2 + 1 Phase 1 N=100 extension)"'
