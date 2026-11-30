#!/bin/bash
# Phase 39: does annealed adsorption survive a reheat when chains are long? Don't start a second copy (pgrep -c -x lmp).
# Needs Phase 38 finished (its equilibrated films and plain rough glasses).
#   Anneal arm, per film (N = 1000: Phase 38 films s1-8; N = 50: Phase 32 L60 h6 films s1-8; rough eps 0.78):
#     in.rough_anneal (relax 500 tau at T = 1, cool q = 1e-3 to 0.52, hold 10^4 tau, cool to 0.2; velocity seed 11111*s
#     as the reference glass) -> in.rough_cycle (reheat 0.2 -> 0.80, cool back, q = 1e-3).
#   Reference arm: the plain glasses that already exist (Phase 38 glass_s*_e0.78, Phase 32 glass_L60_h6_s*_e0.78, same
#     input, same seeds) -> in.rough_cycle.
# 16 anneal chains (≈ 7–8 h each, 1 core) first, then 16 reference cycles (≈ 1 h). ≈ 9 h on 16 cores.
cd "$(dirname "$0")"
L="lmp -sf omp -pk omp 1"
P38=../phase38-longfilm/data; P32=../phase32-box/data
for s in $(seq 1 8); do for f in $P38/equil_s$s.data $P38/glass_s${s}_e0.78_r1e-3.data $P32/equil_L60_h6_s$s.data $P32/glass_L60_h6_s${s}_e0.78_r1e-3.data; do
  [ -s $f ] || { echo "missing $f (Phase 38 not finished?)"; exit 1; }; done; done
jobs() {
  for s in $(seq 1 8); do for N in 1000 50; do
    t=N${N}_s$s; src=$([ $N = 1000 ] && echo $P38/equil_s$s.data || echo $P32/equil_L60_h6_s$s.data)
    g=data/glass_${t}_e0.78_a0.52_t10000.data; c=cyc_${t}_ann
    [ -s data/glass_$c.data ] && continue
    a="true"; [ -s $g ] || a="$L -in in.rough_anneal -var tag $t -var src $src -var eps 0.78 -var seed $((11111*s)) -var Ta 0.52 -var ta 10000 -log logs/log.ann_$t -screen none"
    echo "cd $PWD && $a && $L -in in.rough_cycle -var src $g -var lbl $c -var Tr 0.80 -log logs/log.$c -screen none"
  done; done
  for s in $(seq 1 8); do for N in 1000 50; do
    t=N${N}_s$s; g=$([ $N = 1000 ] && echo $P38/glass_s${s}_e0.78_r1e-3.data || echo $P32/glass_L60_h6_s${s}_e0.78_r1e-3.data); c=cyc_${t}_ref
    [ -s data/glass_$c.data ] || echo "cd $PWD && $L -in in.rough_cycle -var src $g -var lbl $c -var Tr 0.80 -log logs/log.$c -screen none"
  done; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 39 start $(date): $(jobs | wc -l) jobs"
jobs | xargs -P 16 -I{} sh -c '{}'
echo "Done $(date). Now: python anneal39.py"
