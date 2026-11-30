#!/bin/bash
# Live progress for Phase 1 runs. Usage: ./progress.sh   (Ctrl-C to quit)
# Progress = snapshots written to dumps/ (21 per run = done).
cd "$(dirname "$0")"
watch -n 10 '
printf "%-6s %-9s %-24s %s\n" RUN STAGE PROGRESS "LATEST THERMO (step temp press)"
for log in logs/log.N*; do
  N=${log#logs/log.N}
  dump=dumps/equil_N$N.lammpstrj
  n=$(grep -c TIMESTEP $dump 2>/dev/null); n=${n:-0}
  if [ -s data/equil_N$N.data ]; then stage=done; n=21
  elif [ $n -gt 0 ]; then stage=KG-melt
  else stage=push-off; fi
  pct=$(( 100*n/21 ))
  bar=$(printf "%*s" $((pct/5)) "" | tr " " "#")
  th=$(grep -E "^ +[0-9]+ +[0-9.]+ " $log | tail -1 | awk "{printf \"%s %.3f %.2f\", \$1, \$2, \$3}")
  printf "%-6s %-9s [%-20s]%3d%%  %s\n" N$N $stage "$bar" $pct "$th"
done
echo; echo "lmp processes running: $(pgrep -c lmp)"'
