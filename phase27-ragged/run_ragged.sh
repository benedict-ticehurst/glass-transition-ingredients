#!/bin/bash
# Phase 27: rerun Phase 26's 3.8 sigma coolings (plain h4 seeds 1-48, under m3050 seeds 1-48) and the 18 fixed-area bulk
# seeds with snapshots (every 0.02 in T) and potential energy per bead. Same start states and seeds as Phases 21/26.
# Usage: ./run_ragged.sh | ./run_ragged.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-$(seq 1 48)}; BSEEDS=${BSEEDS:-$(seq 1 18)}; JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
jobs() {
  for s in $SEEDS; do t=h9.5_s$s; o=${t}_m3050
    [ -s data/glass_$o.data ] || echo "cd $PWD && $L -in in.under_cool -var tag $t -var src ../phase25-under/data/equil_$t.data -var out $o -var nfrz 4200 -var seed $((11111*s)) -log logs/log.under_$o -screen none"
  done
  for s in $BSEEDS; do
    [ -s data/glass_bulkuni_s$s.data ] || echo "cd $PWD && $L -in in.bulk_uniaxial -var seed $s -log logs/log.bulkuni_s$s -screen none"
  done
  for s in $SEEDS; do t=h4_s$s
    [ -s data/glass_${t}_e0.78_r1e-3.data ] || echo "cd $PWD && $L -in in.plain_cool -var tag $t -var src ../phase26-thinner/data/equil_$t.data -var eps 0.78 -var rate 1e-3 -var seed $((11111*s)) -log logs/log.plain_$t -screen none"
  done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Cooling ($(jobs | wc -l) jobs)"
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python ragged.py"
