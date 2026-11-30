#!/bin/bash
# Phase 35: dynamic local Tg (tau_alpha = 100 tau crossing) by bead-count layer, free vs rough eps 0.78 h20 films.
#   Phase 3 films h20 seeds 1-6 (as Phase 24), velocity seed 11111*s; relax 200 tau at T = 1, cool at q = 1e-3 to T,
#   hold 500 tau, then 2 time origins of 500 tau with 45 log-spaced frames each.
#   T = 0.40, 0.43, 0.46, 0.49 (free + rough) and 0.53 (rough only). 54 runs, ~5.5 h on 16 cores. Don't start a second copy.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; P="-var nrel 40000 -var neq 100000 -var B 100000 -var nblk 2"
jobs() {
  for T in 0.40 0.43 0.46 0.49 0.53; do for s in $(seq 1 6); do src=../phase03-films/data/equil_h20_s$s.data
    o=rough_h20_s${s}_T$T; [ -s data/final_$o.data ] || echo "cd $PWD && $L -in in.alpha -var tag h20_s$s -var src $src -var d 0 -var T $T -var seed $((11111*s)) $P -var out $o -log logs/log.$o -screen none"
    [ $T = 0.53 ] && continue
    o=free_h20_s${s}_T$T; [ -s data/final_$o.data ] || echo "cd $PWD && $L -in in.alpha_free -var tag h20_s$s -var src $src -var T $T -var seed $((11111*s)) $P -log logs/log.$o -screen none"
  done; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 35 ($(jobs | wc -l) runs) $(date)"
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python dyntg.py"
