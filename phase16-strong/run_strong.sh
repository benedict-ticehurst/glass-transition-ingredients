#!/bin/bash
# Phase 16: the Phase 13-15 sequence at stronger adsorption on the rough substrate, eps_ps = 1.3 and 2.0, h = 20, seeds 1-6.
# Per (eps, seed) two chains of jobs:
#   ann: cool with anneal at Ta = 0.52 for 4000 tau (+ first-layer dumps)  ->  reheat-cool cycle to Tr = 0.80
#   ref: plain cooling with probes (as Phase 13)                            ->  reheat-cool cycle to Tr = 0.80
# Plus eps 0.78 anneal-only, seeds 1-3, for the residence (dump) comparison. 27 jobs.
# Usage: ./run_strong.sh | ./run_strong.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-"1 2 3 4 5 6"}
JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
cmds() {
  for s in $SEEDS; do for e in 1.3 2.0; do                         # long chains first
    t=h20_s$s; sd=$((11111*s)); g=data/glass_rough_${t}_e${e}_r1e-3_a0.52_t4000.data; c=cyc_e${e}_s${s}_ann_Tr0.80
    [ -s data/glass_$c.data ] && continue
    a="true"; [ -s $g ] || a="$L -in in.rough_anneal -var tag $t -var eps $e -var seed $sd -var Ta 0.52 -var ta 4000 -log logs/log.ann_e${e}_s$s -screen none"
    echo "cd $PWD && $a && $L -in in.rough_cycle -var src $g -var eps $e -var lbl $c -var Tr 0.80 -log logs/log.$c -screen none"
  done; done
  for s in 1 2 3; do
    [ -s data/glass_rough_h20_s${s}_e0.78_r1e-3_a0.52_t4000.data ] || echo "cd $PWD && $L -in in.rough_anneal -var tag h20_s$s -var eps 0.78 -var seed $((11111*s)) -var Ta 0.52 -var ta 4000 -log logs/log.ann_e0.78_s$s -screen none"
  done
  for s in $SEEDS; do for e in 1.3 2.0; do
    t=h20_s$s; sd=$((11111*s)); g=data/glass_rough_${t}_e${e}_r1e-3.data; c=cyc_e${e}_s${s}_ref_Tr0.80
    [ -s data/glass_$c.data ] && continue
    a="true"; [ -s $g ] || a="$L -in in.rough_cool -var tag $t -var eps $e -var rate 1e-3 -var seed $sd -log logs/log.ref_e${e}_s$s -screen none"
    echo "cd $PWD && $a && $L -in in.rough_cycle -var src $g -var eps $e -var lbl $c -var Tr 0.80 -log logs/log.$c -screen none"
  done; done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python strong.py"
