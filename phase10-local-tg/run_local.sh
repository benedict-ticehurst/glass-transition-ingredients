#!/bin/bash
# Phase 10: re-run the h = 20 cooling runs (q = 1e-3) with a z dump, for layer-resolved Tg.
#   free    : free-standing film     (in.free_cool   = phase05-rate/in.film_cool + dump)
#   smooth  : smooth wall eps_w 2.0  (in.smooth_cool = phase06-supported/in.supp_cool + dump)
#   rough   : rough eps_ps 0.78, 0.235 (in.rough_cool = phase08-rough/in.rough_cool + dump)
# Same seeds as the originals, so the global Tg must reproduce Phases 3/6/8 (built-in check).
# Usage: ./run_local.sh | ./run_local.sh --dry | H=30 ./run_local.sh
# Cost: ~25-40 min per job on 1 core; dumps ~80 MB each. Don't start a second copy while one runs.
cd "$(dirname "$0")"
H=${H:-20}
SEEDS=${SEEDS:-"1 2 3"}
JOBS=${JOBS:-12}
L="lmp -sf omp -pk omp 1"
cmds() {
  for s in $SEEDS; do
    t=h${H}_s$s; sd=$((11111*s))
    [ -s data/glass_free_${t}_r1e-3.data ] || echo "cd $PWD && $L -in in.free_cool -var tag $t -var rate 1e-3 -var seed $sd -log logs/log.free_$t -screen none"
    [ -s data/glass_smooth_${t}_e2.0_r1e-3.data ] || echo "cd $PWD && $L -in in.smooth_cool -var tag $t -var epsw 2.0 -var rate 1e-3 -var seed $sd -log logs/log.smooth_${t}_e2.0 -screen none"
    for e in 0.78 0.235; do
      [ -s data/glass_rough_${t}_e${e}_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag $t -var eps $e -var rate 1e-3 -var seed $sd -log logs/log.rough_${t}_e$e -screen none"
    done
  done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python local_tg.py"
