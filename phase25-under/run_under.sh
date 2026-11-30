#!/bin/bash
# Phase 25: add, don't convert. Arm "under": h = 9.5 films (145 chains), lowest 2650 beads frozen after the T = 1 relax,
# leaving 4600 mobile beads = a Phase 21 h = 6 film. Arm "plain": 18 more h = 6 films on the plain rough substrate
# (Phase 21 protocol, seeds 31-48) to join Phase 21's 30. Seeds 1-48 for "under". Velocity seed 11111*s.
# Usage: ./run_under.sh | ./run_under.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
USEEDS=${USEEDS:-$(seq 1 48)}; PSEEDS=${PSEEDS:-$(seq 31 48)}; JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
stage1() {
  for s in $USEEDS; do t=h9.5_s$s
    [ -s data/equil_$t.data ] || echo "cd $PWD && { [ -s data/film_$t.data ] || python build_film.py --h 9.5 --seed $s -o data/film_$t.data > /dev/null; } && $L -in in.film_equil -var tag $t -var seed $((4928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none"
  done
  for s in $PSEEDS; do t=h6_s$s
    [ -s data/equil_$t.data ] || echo "cd $PWD && { [ -s data/film_$t.data ] || python build_film.py --h 6 --seed $s -o data/film_$t.data > /dev/null; } && $L -in in.film_equil -var tag $t -var seed $((4928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none"
  done
}
stage2() {
  for s in $USEEDS; do t=h9.5_s$s
    [ -s data/glass_${t}_under.data ] || echo "cd $PWD && $L -in in.under_cool -var tag $t -var nfrz 2650 -var seed $((11111*s)) -log logs/log.under_$t -screen none"
  done
  for s in $PSEEDS; do t=h6_s$s
    [ -s data/glass_${t}_e0.78_r1e-3.data ] || echo "cd $PWD && $L -in in.plain_cool -var tag $t -var eps 0.78 -var rate 1e-3 -var seed $((11111*s)) -log logs/log.plain_$t -screen none"
  done
}
if [ "$1" = "--dry" ]; then echo "# stage 1"; stage1; echo "# stage 2"; stage2; exit; fi
echo "Stage 1: build + equilibrate ($(stage1 | wc -l) films)"
stage1 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Stage 2: cooling ($(stage2 | wc -l) jobs)"
stage2 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python under.py"
