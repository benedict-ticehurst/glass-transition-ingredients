#!/bin/bash
# Phase 23: ideal immobilised layer. h = 10 films (h_eff ~ 8.3 sigma) on the plain rough substrate (eps 0.78), seeds 1-12.
# Seeds 1-6: ../phase03-films/data/equil_h10_s*.data. Seeds 7-12: built + equilibrated here (Phase 3/21 protocol, 500k steps).
# Per seed: d = 0 (control), 1.35, 2.5, 4.0 (beads with z < d frozen after the T = 1 relax). Velocity seed 11111*s.
# Usage: ./run_frozen.sh | ./run_frozen.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-$(seq 1 12)}; NEW=${NEW:-$(seq 7 12)}; DS=${DS:-"4.0 2.5 1.35 0"}; JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
src() { [ $1 -le 6 ] && echo ../phase03-films/data/equil_h10_s$1.data || echo data/equil_h10_s$1.data; }
stage1() { for s in $NEW; do t=h10_s$s
  [ -s data/equil_$t.data ] || echo "cd $PWD && { [ -s data/film_$t.data ] || python build_film.py --h 10 --seed $s -o data/film_$t.data > /dev/null; } && $L -in in.film_equil -var tag $t -var seed $((4928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none"
done; }
stage2() { for d in $DS; do for s in $SEEDS; do o=h10_s${s}_d$d
  [ -s data/glass_$o.data ] || echo "cd $PWD && $L -in in.frozen_cool -var tag h10_s$s -var src $(src $s) -var d $d -var seed $((11111*s)) -log logs/log.$o -screen none"
done; done; }
if [ "$1" = "--dry" ]; then echo "# stage 1"; stage1; echo "# stage 2"; stage2; exit; fi
echo "Stage 1: build + equilibrate ($(stage1 | wc -l) films)"
stage1 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Stage 2: cooling ($(stage2 | wc -l) jobs)"
stage2 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python frozen.py"
