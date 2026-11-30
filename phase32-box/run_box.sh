#!/bin/bash
# Phase 32: lateral box size. Films built in a 60 x 60 sigma^2 box (4x the area of every earlier film), Phase 3 protocol.
#   h = 6: seeds 1-8 (18350 beads; build seed 6000+s), cooled on the rough eps 0.78 crystal AND free-standing;
#   h = 4: seeds 1-12 (12250 beads; build seed 4000+s), cooled on the rough eps 0.78 crystal.
#   Equilibration 500k steps between WCA walls (Langevin seed 5928+s), q = 1e-3, velocity seed 11111*s; Phase 28 inputs.
# ~2.7 h on 16 cores. Don't start a second copy while one runs.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"
stage1() {
  for s in $(seq 1 8);  do t=L60_h6_s$s; [ -s data/equil_$t.data ] || echo "cd $PWD && { [ -s data/film_$t.data ] || python ../phase03-films/build_film.py --h 6 --Lxy 60 --seed $((6000+s)) -o data/film_$t.data > /dev/null; } && $L -in in.film_equil -var tag $t -var seed $((5928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none"; done
  for s in $(seq 1 12); do t=L60_h4_s$s; [ -s data/equil_$t.data ] || echo "cd $PWD && { [ -s data/film_$t.data ] || python ../phase03-films/build_film.py --h 4 --Lxy 60 --seed $((4000+s)) -o data/film_$t.data > /dev/null; } && $L -in in.film_equil -var tag $t -var seed $((5928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none"; done
}
stage2() {
  for s in $(seq 1 8); do t=L60_h6_s$s
    [ -s data/glass_${t}_e0.78_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag $t -var src data/equil_$t.data -var eps 0.78 -var rate 1e-3 -var seed $((11111*s)) -log logs/log.rough_$t -screen none"
  done
  for s in $(seq 1 12); do t=L60_h4_s$s
    [ -s data/glass_${t}_e0.78_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag $t -var src data/equil_$t.data -var eps 0.78 -var rate 1e-3 -var seed $((11111*s)) -log logs/log.rough_$t -screen none"
  done
  for s in $(seq 1 8); do t=L60_h6_s$s
    [ -s data/glass_$t.data ] || echo "cd $PWD && $L -in in.free_cool -var tag $t -var src data/equil_$t.data -var out $t -var rate 1e-3 -var seed $((11111*s)) -log logs/log.free_$t -screen none"
  done
}
if [ "$1" = "--dry" ]; then echo "# stage 1"; stage1; echo "# stage 2"; stage2; exit; fi
echo "Stage 1: build + equilibrate ($(stage1 | wc -l) films)"
stage1 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Stage 2: cooling ($(stage2 | wc -l) jobs)"
stage2 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python box.py"
