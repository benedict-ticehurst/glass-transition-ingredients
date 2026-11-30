#!/bin/bash
# Build -> equilibrate (walls) -> release + cool, for every (thickness, seed).
# Usage: ./run_films.sh
#        HS="6 10" SEEDS="1 2" JOBS=4 RATE=1e-3 ./run_films.sh
# Cost per job (1 core): roughly (h/10) x (35 min equil + 25 min cooling)
#   h=6 ~ 40 min | h=10 ~ 1 h | h=20 ~ 2 h | h=30 ~ 3 h

cd "$(dirname "$0")"
HS=${HS:-"6 10 15 20 30"}
SEEDS=${SEEDS:-"1 2 3"}
JOBS=${JOBS:-12}
RATE=${RATE:-1e-3}
EQ=${EQ:-500000}

# thickest first so the long jobs start early
for h in $(echo $HS | tr ' ' '\n' | sort -rn); do
  for s in $SEEDS; do
    tag=h${h}_s${s}
    if [ -s data/glass_${tag}.data ]; then echo "skip $tag (done)" >&2; continue; fi
    echo "cd $PWD && \
      { [ -s data/film_${tag}.data ] || python build_film.py --h $h --seed $s -o data/film_${tag}.data > /dev/null; } && \
      { [ -s data/equil_${tag}.data ] || lmp -sf omp -pk omp 1 -in in.film_equil -var tag $tag -var seed $((4928+s)) -var nsteps $EQ -log logs/log.equil_${tag} -screen none; } && \
      lmp -sf omp -pk omp 1 -in in.film_cool -var tag $tag -var rate $RATE -var seed $((11111*s)) -log logs/log.cool_${tag} -screen none"
  done
done | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python analyze_films.py"
