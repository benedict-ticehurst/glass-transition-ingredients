#!/bin/bash
# Phase 7: layer dynamics of supported film h20_s1 for several substrate strengths and T.
# Usage: ./run_supp_layers.sh
#        EPS="1.0" TS="0.55" THREADS=1 JOBS=4 ./run_supp_layers.sh
#        ./run_supp_layers.sh --dry
# Run lengths as Phase 4 (>= 10 tau_alpha). T = 0.47 is the long one (~3 h with 2 threads).
# Bulk reference tau comes from ../phase04-layers (same T, same protocol). Don't start a second copy.

cd "$(dirname "$0")"
FILM=${FILM:-h20_s1}
EPS=${EPS:-"0.5 2.0"}
TS=${TS:-"0.47 0.50 0.55 0.60"}
THREADS=${THREADS:-2}
JOBS=${JOBS:-8}
declare -A NEQ=( [0.60]=20000 [0.55]=40000 [0.50]=100000 [0.47]=300000 )
src=../phase03-films/data/equil_${FILM}.data

jobs() {
  for T in $TS; do
    n=${NEQ[$T]:-100000}
    for e in $EPS; do
      tag=${FILM}_e${e}_T$T
      if [ -s data/final_$tag.data ]; then echo "skip $tag (done)" >&2; continue; fi
      echo "cd $PWD && OMP_NUM_THREADS=$THREADS lmp -sf omp -pk omp $THREADS -in in.supp_layers -var src $src -var epsw $e -var T $T -var neq $n -var nblk $n -var tag $tag -log logs/log.$tag -screen none"
    done
  done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python supp_layers.py"
