#!/bin/bash
# Phase 31: 5 sigma films on the strongly adsorbing rough substrate, 30 seeds each at eps_ps = 1.3 and 2.0.
#   h6 seeds 1-30 (saved states: 1-6 Phase 3, 7-30 Phase 21), velocity seed 11111*s, q = 1e-3, Phase 28 input.
#   Seeds 1-6 rerun Phase 17's runs bit for bit (reproducibility check). ~70 min on 16 cores.
# Don't start a second copy while one runs.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"
jobs() {
  for e in 2.0 1.3; do for s in $(seq 1 30); do
    [ $s -le 6 ] && src=../phase03-films/data/equil_h6_s$s.data || src=../phase21-thin-stats/data/equil_h6_s$s.data
    [ -s data/glass_h6_s${s}_e${e}_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag h6_s$s -var src $src -var eps $e -var rate 1e-3 -var seed $((11111*s)) -log logs/log.h6_s${s}_e$e -screen none"
  done; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Cooling ($(jobs | wc -l) jobs)"
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python strong.py"
