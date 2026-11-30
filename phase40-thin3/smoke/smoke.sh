#!/bin/bash
# Phase 40 smoke: 2 new h3 films (seeds 101, 102) built + equilibrated (production protocol), then fast (1e-2) coolings:
# rough eps 1.3 and free for both h3 films, and rough eps 1.3 + free for one Phase 26 h4 film (seed 101 does not exist there: use s48).
cd "$(dirname "$0")"; L="lmp -sf omp -pk omp 1"
for s in 101 102; do t=h3_s$s
  ( python build_film.py --h 3 --seed $s -o data/film_$t.data > /dev/null && $L -in in.film_equil -var tag $t -var seed $((4928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none ) &
done; wait
for s in 101 102; do t=h3_s$s
  $L -in in.rough_cool -var tag $t -var eps 1.3 -var rate 1e-2 -var seed $((11111*s)) -log logs/log.rough_$t -screen none &
  $L -in in.free_cool -var tag $t -var rate 1e-2 -var seed $((11111*s)) -log logs/log.free_$t -screen none &
done
$L -in in.rough_cool -var tag h4_s48 -var src ../../phase26-thinner/data/equil_h4_s48.data -var eps 1.3 -var rate 1e-2 -var seed 533328 -log logs/log.rough_h4_s48 -screen none &
$L -in in.free_cool -var tag h4_s48 -var src ../../phase26-thinner/data/equil_h4_s48.data -var rate 1e-2 -var seed 533328 -log logs/log.free_h4_s48 -screen none &
wait; echo SMOKE DONE
