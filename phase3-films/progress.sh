#!/bin/bash
# Live progress for Phase 3 films. Usage: ./progress.sh  (Ctrl-C to quit)
cd "$(dirname "$0")"
watch -n 15 '
printf "%-8s %-10s %-24s %s\n" FILM STAGE PROGRESS DETAIL
for f in data/film_h*_s*.data; do
  [ -e "$f" ] || { echo "no films built yet"; break; }
  tag=$(basename $f .data); tag=${tag#film_}
  N=$(grep -m1 nsteps logs/log.equil_$tag 2>/dev/null | awk "{print \$4}")
  if [ -s data/glass_$tag.data ]; then st=done; pct=100; det="finished"
  elif [ -s data/cool_$tag.dat ]; then n=$(grep -vc "^#" data/cool_$tag.dat); st=cooling; pct=$((100*n/80)); det="window $n/80"
  elif [ -e logs/log.cool_$tag ]; then st=releasing; pct=0; det="relax at T=1"
  elif [ -e logs/log.equil_$tag ]; then
    step=$(grep -E "^ +[0-9]+ +[0-9.]+ " logs/log.equil_$tag | tail -1 | awk "{print \$1}")
    if grep -q reset_timestep logs/log.equil_$tag; then st=equil; pct=$((100*${step:-0}/500000)); det="step ${step:-0}/500000"
    else st=push-off; pct=0; det=""; fi
  else st=queued; pct=0; det=""; fi
  bar=$(printf "%*s" $((pct/5)) "" | tr " " "#")
  printf "%-8s %-10s [%-20s]%3d%%  %s\n" $tag $st "$bar" $pct "$det"
done
echo; echo "lmp processes: $(pgrep -c -x lmp)"'
