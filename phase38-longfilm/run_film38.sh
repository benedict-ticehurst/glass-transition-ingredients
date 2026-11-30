#!/bin/bash
# Phase 38: N = 1000 films in a 60 x 60 sigma^2 box. Don't start a second copy (check pgrep -c -x lmp first).
#   Stage A: 8 films (h = 6 build, 18 chains x 1000, build seed 38000+s): push-off, then 40000 tau of WCA + double-bridging
#            bond swaps between walls (in.film_swap), 2 MPI ranks each; data snapshots every 5000 tau (k = 0..8).
#   Stage B: relabel the final snapshot (relabel.py), then cool each film free-standing and on the rough eps 0.78 crystal
#            with Phase 32's unchanged inputs, q = 1e-3, velocity seed 11111*s (16 jobs, 1 core each).
# ~ 6 h + ~ 1 h on 16 cores.
cd "$(dirname "$0")"
L="lmp -sf omp -pk omp 1"
echo "Phase 38 stage A $(date)"
for s in $(seq 1 8); do
  [ -s data/snap_s${s}_8.data ] && continue
  [ -s data/film_s$s.data ] || python build_film_swap.py --N 1000 --h 6 --Lxy 60 --seed $((38000+s)) -o data/film_s$s.data > /dev/null
  mpirun -np 2 lmp -in in.film_swap -var tag s$s -var seed $s -var nsnap 500000 -var nsnaps 8 -log logs/log.equil_s$s -screen none &
done; wait
echo "Stage A done $(date)"
for s in $(seq 1 8); do [ -s data/equil_s$s.data ] || python relabel.py data/snap_s${s}_8.data data/equil_s$s.data; done
echo "Phase 38 stage B $(date)"
jobs_b() {
  for s in $(seq 1 8); do
    [ -s data/glass_s${s}_e0.78_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag s$s -var src data/equil_s$s.data -var eps 0.78 -var rate 1e-3 -var seed $((11111*s)) -log logs/log.rough_s$s -screen none"
    [ -s data/glass_s$s.data ] || echo "cd $PWD && $L -in in.free_cool -var tag s$s -var src data/equil_s$s.data -var out s$s -var rate 1e-3 -var seed $((11111*s)) -log logs/log.free_s$s -screen none"
  done
}
jobs_b | xargs -P 16 -I{} sh -c '{}'
echo "Done $(date). Now: python film38.py"
