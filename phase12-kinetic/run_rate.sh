#!/bin/bash
# Phase 12: is the adsorbed-layer Tg kinetic? Re-run the Phase 10 local-Tg cooling at two other rates.
#   systems: free-standing, rough eps_ps = 0.78 (the one with local Tg ~ 0.61); h = 20; seeds 1-6
#   rates  : 3e-4 (3.3x slower, ~2-3 h per job) and 1e-2 (10x faster, ~5 min per job)
#   q = 1e-3 reference = ../phase10-local-tg (seeds 1-9).
# Rough dumps carry x y z (in-plane order of the bottom layer); free dumps z only.
# Usage: ./run_rate.sh | ./run_rate.sh --dry | RATES=3e-4 ./run_rate.sh
# Slow jobs are listed first so they start immediately. Don't start a second copy while one runs.
cd "$(dirname "$0")"
H=${H:-20}
SEEDS=${SEEDS:-"1 2 3 4 5 6"}
RATES=${RATES:-"3e-4 1e-2"}
JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
cmds() {
  for r in $RATES; do
    for s in $SEEDS; do
      t=h${H}_s$s; sd=$((11111*s))
      [ -s data/glass_rough_${t}_e0.78_r$r.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag $t -var eps 0.78 -var rate $r -var seed $sd -log logs/log.rough_${t}_e0.78_r$r -screen none"
      [ -s data/glass_free_${t}_r$r.data ] || echo "cd $PWD && $L -in in.free_cool -var tag $t -var rate $r -var seed $sd -log logs/log.free_${t}_r$r -screen none"
    done
  done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python ../phase10-local-tg/local_tg.py --rate 3e-4   (and --rate 1e-2), python order.py"
