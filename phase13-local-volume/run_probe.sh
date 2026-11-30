#!/bin/bash
# Phase 13: local Tg from two independent local observables, per 0.5-sigma height bin, every dT = 0.01 window:
#   Voronoi volume per bead (local specific volume) and Debye-Waller factor <u^2>(1 tau).
# Same films, seeds and q = 1e-3 protocol as Phase 10 (inputs are copies with in-run probes instead of z dumps).
#   free | smooth eps_w 2.0 | rough eps_ps 0.78 | rough eps_ps 0.235 ; h = 20 ; seeds 1-6 (24 jobs, ~1 h each)
# Usage: ./run_probe.sh | ./run_probe.sh --dry | SEEDS="1 2" ./run_probe.sh
# Don't start a second copy while one runs.
cd "$(dirname "$0")"
H=${H:-20}
SEEDS=${SEEDS:-"1 2 3 4 5 6"}
JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
cmds() {
  for s in $SEEDS; do
    t=h${H}_s$s; sd=$((11111*s))
    [ -s data/glass_free_${t}_r1e-3.data ] || echo "cd $PWD && $L -in in.free_cool -var tag $t -var rate 1e-3 -var seed $sd -log logs/log.free_${t}_r1e-3 -screen none"
    [ -s data/glass_smooth_${t}_e2.0_r1e-3.data ] || echo "cd $PWD && $L -in in.smooth_cool -var tag $t -var epsw 2.0 -var rate 1e-3 -var seed $sd -log logs/log.smooth_${t}_e2.0_r1e-3 -screen none"
    for e in 0.78 0.235; do
      [ -s data/glass_rough_${t}_e${e}_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag $t -var eps $e -var rate 1e-3 -var seed $sd -log logs/log.rough_${t}_e${e}_r1e-3 -screen none"
    done
  done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python probe_tg.py"
