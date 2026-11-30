#!/bin/bash
# Phase 14: anneal the adsorbed layer. Cool at q = 1e-3 to Ta, hold ta tau, finish cooling; Phase 13 probes.
#   rough eps_ps 0.78: (Ta, ta) = (0.60, 1000) (0.60, 4000) (0.52, 4000)
#   free (control):    (0.60, 4000) (0.52, 4000)
#   h = 20, seeds 1-6 -> 30 jobs; the ta = 0 reference is Phase 13 (same films, seeds, protocol).
# Usage: ./run_anneal.sh | ./run_anneal.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-"1 2 3 4 5 6"}
JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
cmds() {
  for a in "0.60 4000" "0.52 4000" "0.60 1000"; do        # long jobs first
    set -- $a; Ta=$1; ta=$2
    for s in $SEEDS; do
      t=h20_s$s; sd=$((11111*s))
      o=rough_${t}_e0.78_r1e-3_a${Ta}_t${ta}
      [ -s data/glass_$o.data ] || echo "cd $PWD && $L -in in.rough_anneal -var tag $t -var eps 0.78 -var seed $sd -var Ta $Ta -var ta $ta -log logs/log.$o -screen none"
      [ "$ta" = 1000 ] && continue
      o=free_${t}_r1e-3_a${Ta}_t${ta}
      [ -s data/glass_$o.data ] || echo "cd $PWD && $L -in in.free_anneal -var tag $t -var seed $sd -var Ta $Ta -var ta $ta -log logs/log.$o -screen none"
    done
  done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python anneal_tg.py"
