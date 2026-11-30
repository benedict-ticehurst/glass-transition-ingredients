#!/bin/bash
# Phase 5: cool films + fixed-area bulk control at several rates.
# q = 1e-3 results are reused from Phase 3 (not rerun here).
# Usage: ./run_rate.sh                       (default: rates 3e-4 1e-2, h = 6 10 20, seeds 1-3)
#        RATES="1e-4" HS="6 20" ./run_rate.sh
# Cost per job (1 core): q=1e-2 ~5-15 min | q=3e-4 ~1-2.5 h | q=1e-4 ~3-7 h (h=20 slowest)
# Put the slowest rate FIRST in RATES so the long jobs start first.

cd "$(dirname "$0")"
RATES=${RATES:-"3e-4 1e-2"}
HS=${HS:-"20 10 6"}
SEEDS=${SEEDS:-"1 2 3"}
JOBS=${JOBS:-12}

jobs() {
  for r in $RATES; do
    for s in $SEEDS; do
      for h in $HS; do
        tag=h${h}_s${s}_r${r}
        [ -s data/glass_${tag}.data ] && { echo "skip $tag" >&2; continue; }
        echo "cd $PWD && lmp -sf omp -pk omp 1 -in in.film_cool -var tag h${h}_s${s} -var rate $r -var seed $((11111*s)) -log logs/log.${tag} -screen none"
      done
      tag=bulkuni_s${s}_r${r}
      [ -s data/glass_${tag}.data ] && { echo "skip $tag" >&2; continue; }
      echo "cd $PWD && lmp -sf omp -pk omp 1 -in in.bulk_uniaxial -var seed $s -var rate $r -log logs/log.${tag} -screen none"
    done
  done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python analyze_rate.py"
