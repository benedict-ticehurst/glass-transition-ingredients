#!/bin/bash
# Cool every (N, rate, seed) combination in parallel.
# Usage: ./run_cool.sh
#        NS="10 20 50" RATES="1e-3" SEEDS="11111 22222 33333" JOBS=9 ./run_cool.sh
# Rough cost (10k beads, 1 core, q = 1e-3): ~30-40 min per run.
# Only runs chain lengths whose Phase 1 melt passed msid.py!

cd "$(dirname "$0")"
NS=${NS:-"10 20 50"}
RATES=${RATES:-"1e-3"}
SEEDS=${SEEDS:-"11111 22222 33333"}
JOBS=${JOBS:-9}

for N in $NS; do
  [ -s ../phase01-bulk-melt/data/equil_N${N}.data ] || { echo "no Phase 1 melt for N=$N" >&2; continue; }
  for r in $RATES; do
    for s in $SEEDS; do
      tag=N${N}_r${r}_s${s}
      if [ -s data/glass_${tag}.data ]; then echo "skip $tag (done)" >&2; continue; fi
      echo "lmp -sf omp -pk omp 1 -in in.cool -var N $N -var rate $r -var seed $s -log logs/log.${tag} -screen none"
    done
  done
done | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python analyze_tg.py"
