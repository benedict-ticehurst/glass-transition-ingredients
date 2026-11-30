#!/bin/bash
# Phase 11: replicate Phase 10 (layer-resolved Tg) with NEW seeds 4-9 at h = 20.
#   stage 1: build + equilibrate the films with the exact Phase 3 recipe
#            (files go to ../phase03-films/data/equil_h20_s<seed>.data, usable by every phase)
#   stage 2: the 4 Phase 10 cooling runs per seed (free / smooth 2.0 / rough 0.78 / rough 0.235)
#            via ../phase10-local-tg/run_local.sh (outputs land in phase10-local-tg/)
# Usage: ./run_more_seeds.sh            SEEDS="4 5" ./run_more_seeds.sh
# Cost: stage 1 ~40 min (6 in parallel), stage 2 ~80 min (24 jobs, 16 at a time).
# Both stages skip finished work. Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-"4 5 6 7 8 9"}
H=20
P3=$(cd ../phase03-films && pwd)
for s in $SEEDS; do
  tag=h${H}_s$s
  [ -s $P3/data/equil_$tag.data ] && { echo "skip equil $tag" >&2; continue; }
  echo "cd $P3 && { [ -s data/film_$tag.data ] || python build_film.py --h $H --seed $s -o data/film_$tag.data > /dev/null; } && lmp -sf omp -pk omp 1 -in in.film_equil -var tag $tag -var seed $((4928+s)) -var nsteps 500000 -log logs/log.equil_$tag -screen none"
done | xargs -P 16 -I{} sh -c '{}'
echo "stage 1 done: $(ls $P3/data/equil_h20_s*.data | wc -l) h20 films"
SEEDS="$SEEDS" JOBS=16 ../phase10-local-tg/run_local.sh
echo "Done. Now: cd ../phase10-local-tg && python local_tg.py --seeds 4 5 6 7 8 9   (replication)  and  python local_tg.py  (all 9)"
