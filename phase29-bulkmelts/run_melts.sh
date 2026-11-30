#!/bin/bash
# Phase 29: 16 independent N = 50 melts (Phase 1 protocol), each cooled at fixed area with 2 velocity seeds.
# Per melt m (one core): build (chain seed 100+m) -> equilibrate (Langevin seed 4928+100m, 500k steps = 5000 tau)
#                         -> cool v = 1, 2 (velocity seed 11111*v, the Phase 28 bulk input). ~80 min.
cd "$(dirname "$0")"
L="lmp -sf omp -pk omp 1"
for m in $(seq 1 16); do
  echo "cd $PWD && \
{ [ -s data/melt_m$m.data ] || python ../phase01-bulk-melt/build_melt.py --N 50 --seed $((100+m)) -o data/melt_m$m.data > /dev/null; } && \
{ [ -s data/equil_m$m.data ] || $L -in in.equil -var N 50 -var m $m -var seed $((4928+100*m)) -var nsteps 500000 -log logs/log.equil_m$m -screen none; } && \
for v in 1 2; do [ -s data/glass_m${m}_v\$v.data ] || $L -in in.bulk_uniaxial -var seed \$v -var src data/equil_m$m.data -var out m${m}_v\$v -log logs/log.cool_m${m}_v\$v -screen none; done"
done | xargs -P 16 -I{} sh -c '{}'
echo "Done. Now: python msid_check.py && python bulkmelts.py"
