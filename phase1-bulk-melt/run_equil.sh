#!/bin/bash
# Build + equilibrate melts for several chain lengths in parallel.
# Usage: ./run_equil.sh                  (default N list)
#        NS="10 20" ./run_equil.sh
#
# Run length scales with the Rouse time (~ N^2): nsteps = max(5e5, 200*N^2).
# Rough cost (10k beads, 1 core): N=10,20 ~ 15 min | N=50 ~ 15 min | N=100 ~ 1 h

cd "$(dirname "$0")"
NS=${NS:-"10 20 50 100"}
JOBS=${JOBS:-4}

for N in $NS; do
  [ -s data/melt_N${N}.data ] || python build_melt.py --N $N -o data/melt_N${N}.data >&2
  if [ -s data/equil_N${N}.data ]; then echo "skip N=$N (done)" >&2; continue; fi
  steps=$(( 200*N*N > 500000 ? 200*N*N : 500000 ))
  echo "lmp -sf omp -pk omp 1 -in in.equil -var N $N -var nsteps $steps -log logs/log.N${N} -screen none"
done | xargs -P "$JOBS" -I{} sh -c '{}'

echo "Done. Check equilibration: python msid.py"
