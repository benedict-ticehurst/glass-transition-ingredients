#!/bin/bash
# Phase 40 (Track B): films thinner than 4 sigma, free vs rough eps 1.3 (30x30 box, N = 50, q = 1e-3).
#   stage 1: 24 new h = 3 films (2300 beads; Phase 26 build + 500k-step wall equilibration, equil seed 4928+s)
#   stage 2: 64 coolings: h3 (new) and h4 (Phase 26 equil_h4_s1-24) on rough eps 1.3 (in.rough_cool, seeds 1-24), plus a
#            free-standing rupture check (in.free_cool, seeds 1-8; smoke: free films this thin rupture at T = 1).
#            Velocity seed 11111*s. Inputs = Phase 28's, unchanged.
# Usage: ./run_thin40.sh | ./run_thin40.sh --dry      Don't start a second copy while one runs; skips finished jobs.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; SEEDS=${SEEDS:-$(seq 1 24)}; L="lmp -sf omp -pk omp 1"
stage1() {
  for s in $SEEDS; do t=h3_s$s
    [ -s data/equil_$t.data ] || echo "cd $PWD && { [ -s data/film_$t.data ] || python build_film.py --h 3 --seed $s -o data/film_$t.data > /dev/null; } && $L -in in.film_equil -var tag $t -var seed $((4928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none"
  done
}
stage2() {
  for H in 3 4; do for s in $SEEDS; do t=h${H}_s$s
    [ $H = 4 ] && src=../phase26-thinner/data/equil_$t.data || src=data/equil_$t.data
    [ -s data/glass_${t}_e1.3_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag $t -var src $src -var eps 1.3 -var rate 1e-3 -var seed $((11111*s)) -log logs/log.rough_$t -screen none"
    [ $s -le 8 ] && { [ -s data/glass_$t.data ] || echo "cd $PWD && $L -in in.free_cool -var tag $t -var src $src -var rate 1e-3 -var seed $((11111*s)) -log logs/log.free_$t -screen none"; }
  done; done
}
if [ "$1" = "--dry" ]; then echo "# stage 1"; stage1; echo "# stage 2"; stage2; exit; fi
echo "Phase 40 stage 1: $(stage1 | wc -l) h3 films  $(date)"
stage1 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Phase 40 stage 2: $(stage2 | wc -l) coolings  $(date)"
stage2 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python thin40.py"
