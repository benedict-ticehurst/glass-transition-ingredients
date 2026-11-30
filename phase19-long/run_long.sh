#!/bin/bash
# Phase 19: the Phase 13-17 tests with longer, weakly entangled chains, N = 200 (N = 50 before), h = 20, seeds 1-6.
# Stage 1 (equilibration, WCA, T = 1, 60000 tau): 6 films (2 threads each) + one 20000-bead bulk melt (4 threads).
# Stage 2 (36 jobs, 1 thread each):
#   per seed, eps_ps 0.78 and 2.0:  ann = cool with anneal at Ta = 0.52 for 4000 tau (+ first-layer dumps) -> cycle to Tr 0.80
#                                   ref = plain cooling with probes                                         -> cycle to Tr 0.80
#   per seed: free-standing film cooling with probes; fixed-area bulk cooling (seed = velocities, one melt).
# Usage: ./run_long.sh | ./run_long.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-"1 2 3 4 5 6"}
EQ=${EQ:-6000000}
L="lmp -sf omp -pk omp 1"
stage1() {
  [ -s data/equil_N200.data ] || echo "cd $PWD && lmp -sf omp -pk omp 4 -in in.equil -var N 200 -var seed 5200 -var nsteps $EQ -log logs/log.equil_N200 -screen none"
  for s in $SEEDS; do t=h20_s$s
    [ -s data/equil_$t.data ] && continue
    echo "cd $PWD && { [ -s data/film_$t.data ] || python build_film.py --N 200 --h 20 --seed $s -o data/film_$t.data > /dev/null; } && lmp -sf omp -pk omp 2 -in in.film_equil -var tag $t -var seed $((4928+s)) -var nsteps $EQ -log logs/log.equil_$t -screen none"
  done
}
stage2() {
  for s in $SEEDS; do for e in 2.0 0.78; do                        # long chains first
    t=h20_s$s; sd=$((11111*s)); g=data/glass_rough_${t}_e${e}_r1e-3_a0.52_t4000.data; c=cyc_e${e}_s${s}_ann_Tr0.80
    [ -s data/glass_$c.data ] && continue
    a="true"; [ -s $g ] || a="$L -in in.rough_anneal -var tag $t -var eps $e -var seed $sd -var Ta 0.52 -var ta 4000 -log logs/log.ann_e${e}_s$s -screen none"
    echo "cd $PWD && $a && $L -in in.rough_cycle -var src $g -var eps $e -var lbl $c -var Tr 0.80 -log logs/log.$c -screen none"
  done; done
  for s in $SEEDS; do for e in 2.0 0.78; do
    t=h20_s$s; sd=$((11111*s)); g=data/glass_rough_${t}_e${e}_r1e-3.data; c=cyc_e${e}_s${s}_ref_Tr0.80
    [ -s data/glass_$c.data ] && continue
    a="true"; [ -s $g ] || a="$L -in in.rough_cool -var tag $t -var eps $e -var rate 1e-3 -var seed $sd -log logs/log.ref_e${e}_s$s -screen none"
    echo "cd $PWD && $a && $L -in in.rough_cycle -var src $g -var eps $e -var lbl $c -var Tr 0.80 -log logs/log.$c -screen none"
  done; done
  for s in $SEEDS; do
    [ -s data/glass_free_h20_s${s}_r1e-3.data ] || echo "cd $PWD && $L -in in.free_cool -var tag h20_s$s -var rate 1e-3 -var seed $((11111*s)) -log logs/log.free_s$s -screen none"
    [ -s data/glass_bulkuni_s$s.data ] || echo "cd $PWD && $L -in in.bulk_uniaxial -var seed $s -log logs/log.bulkuni_s$s -screen none"
  done
}
if [ "$1" = "--dry" ]; then echo "# stage 1"; stage1; echo "# stage 2"; stage2; exit; fi
echo "Stage 1: equilibration ($(stage1 | wc -l) jobs)"
stage1 | xargs -P 7 -I{} sh -c '{}'
for s in $SEEDS; do [ -s data/equil_h20_s$s.data ] || { echo "equil_h20_s$s missing, stopping"; exit 1; }; done
[ -s data/equil_N200.data ] || { echo "equil_N200 missing, stopping"; exit 1; }
echo "Stage 2: production ($(stage2 | wc -l) jobs)"
stage2 | xargs -P 16 -I{} sh -c '{}'
echo "Done. Now: python long.py"
