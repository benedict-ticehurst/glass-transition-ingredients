#!/bin/bash
# Phase 4: isothermal runs of one film + bulk reference at several T.
# Usage: ./run_layers.sh                 (film h20_s1 + bulk, all T)
#        FILM=h30_s1 TS="0.50 0.47" ./run_layers.sh
#
# Run lengths scale with the expected tau_alpha (>= 10 tau_alpha each):
#   T     equil steps   block steps (x4 blocks)
#   0.60     20k            20k
#   0.55     40k            40k
#   0.50    100k           100k
#   0.47    300k           300k      (~3-5 h for the h=20 film on 1 core)
# Film jobs wait until Phase 3 has written ../phase03-films/data/equil_${FILM}.data.

cd "$(dirname "$0")"
FILM=${FILM:-h20_s1}
TS=${TS:-"0.47 0.50 0.55 0.60"}
JOBS=${JOBS:-8}
declare -A NEQ=( [0.60]=20000 [0.55]=40000 [0.50]=100000 [0.47]=300000 [0.45]=600000 )

src=../phase03-films/data/equil_${FILM}.data
for T in $TS; do
  n=${NEQ[$T]:-100000}
  for sys in bulk film; do
    if [ $sys = bulk ]; then tag=bulk_T$T; s=../phase01-bulk-melt/data/equil_N50.data; wait_for=":"
    else tag=${FILM}_T$T; s=$src; wait_for="until [ -s $src ]; do sleep 60; done"; fi
    if [ -s data/final_$tag.data ]; then echo "skip $tag (done)" >&2; continue; fi
    echo "cd $PWD && $wait_for && lmp -sf omp -pk omp 1 -in in.layers -var sys $sys -var src $s -var T $T -var neq $n -var nblk $n -var tag $tag -log logs/log.$tag -screen none"
  done
done | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python layers.py --film $FILM"
