#!/bin/bash
# Phase 30: the 5 sigma results at a 3.3x slower cooling rate (q = 3e-4 instead of 1e-3).
#   rough eps 0.78 and free h6 films, seeds 7-30 (the Phase 21/28 saved states, velocity seed 11111*s);
#   bulk: the 16 independent Phase 29 melts, velocity seed 1. Inputs = Phase 28/29 inputs, only the rate differs.
# ~3.2 h on 16 cores, longest (bulk) first. Don't start a second copy while one runs.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; R=3e-4
jobs() {
  for m in $(seq 1 16); do [ -s data/glass_m${m}_v1_r$R.data ] || echo "cd $PWD && $L -in in.bulk_uniaxial -var seed 1 -var rate $R -var src ../phase29-bulkmelts/data/equil_m$m.data -var out m${m}_v1_r$R -log logs/log.bulk_m$m -screen none"; done
  for s in $(seq 7 30); do
    [ -s data/glass_h6_s${s}_e0.78_r$R.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag h6_s$s -var src ../phase21-thin-stats/data/equil_h6_s$s.data -var eps 0.78 -var rate $R -var seed $((11111*s)) -log logs/log.rough_h6_s$s -screen none"
    [ -s data/glass_h6_s${s}_r$R.data ] || echo "cd $PWD && $L -in in.free_cool -var tag h6_s$s -var src ../phase21-thin-stats/data/equil_h6_s$s.data -var out h6_s${s}_r$R -var rate $R -var seed $((11111*s)) -log logs/log.free_h6_s$s -screen none"
  done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Cooling ($(jobs | wc -l) jobs)"
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python rate.py"
