#!/bin/bash
# Phase 15: reheat-cool cycles (q = 1e-3 both ways, no hold) of stored glasses, h = 20, seeds 1-6.
#   ref = Phase 13 glass (no anneal), ann = Phase 14 glass annealed at Ta = 0.52 for 4000 tau
#   rough eps_ps 0.78: {ref, ann} x Tr {0.65, 0.80};  free (control): {ref, ann} x Tr 0.65   -> 36 jobs (~30-40 min each)
# Usage: ./run_cycle.sh | ./run_cycle.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-"1 2 3 4 5 6"}
JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
P13=../phase13-local-volume/data; P14=../phase14-anneal/data
cmds() {
  for s in $SEEDS; do
    for Tr in 0.65 0.80; do
      for h in ref ann; do
        src=$P13/glass_rough_h20_s${s}_e0.78_r1e-3.data; [ $h = ann ] && src=$P14/glass_rough_h20_s${s}_e0.78_r1e-3_a0.52_t4000.data
        o=rough_s${s}_${h}_Tr${Tr}
        [ -s data/glass_$o.data ] || echo "cd $PWD && $L -in in.rough_cycle -var src $src -var lbl $o -var Tr $Tr -log logs/log.$o -screen none"
        [ $Tr = 0.80 ] && continue
        src=$P13/glass_free_h20_s${s}_r1e-3.data; [ $h = ann ] && src=$P14/glass_free_h20_s${s}_r1e-3_a0.52_t4000.data
        o=free_s${s}_${h}_Tr${Tr}
        [ -s data/glass_$o.data ] || echo "cd $PWD && $L -in in.free_cycle -var src $src -var lbl $o -var Tr $Tr -log logs/log.$o -screen none"
      done
    done
  done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python cycle_tg.py"
