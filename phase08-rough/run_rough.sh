#!/bin/bash
# Phase 8: rough substrate. Runs both parts in one queue (long layer jobs first):
#   layers: h20_s1, EPS x T = 0.47 0.50 0.55 0.60 (isothermal, 4 blocks)   -> python rough_layers.py
#   cool:   EPS x h = 6 10 20 x seeds 1-3 at q = 1e-3                      -> python analyze_rough.py
# EPS: 0.235 and 0.78 match the adsorption energy/area of the smooth walls eps_w = 0.5 and 2.0
# (from calibrate: see README). Usage: ./run_rough.sh | ./run_rough.sh --dry | PART=cool ./run_rough.sh
# Don't start a second copy while one runs.
cd "$(dirname "$0")"
EPS=${EPS:-"0.235 0.78"}
TS=${TS:-"0.47 0.50 0.55 0.60"}
HS=${HS:-"20 10 6"}
SEEDS=${SEEDS:-"1 2 3"}
PART=${PART:-"layers cool"}
JOBS=${JOBS:-16}
declare -A NEQ=( [0.60]=20000 [0.55]=40000 [0.50]=100000 [0.47]=300000 )
L="lmp -sf omp -pk omp 1"
jobs() {
  if [[ $PART == *layers* ]]; then
    for T in $TS; do for e in $EPS; do
      tag=h20_s1_e${e}_T$T; n=${NEQ[$T]}
      [ -s data/final_$tag.data ] && { echo "skip $tag" >&2; continue; }
      echo "cd $PWD && $L -in in.rough_layers -var eps $e -var T $T -var neq $n -var nblk $n -var tag $tag -log logs/log.$tag -screen none"
    done; done
  fi
  if [[ $PART == *cool* ]]; then
    for h in $HS; do for e in $EPS; do for s in $SEEDS; do
      tag=h${h}_s$s; out=${tag}_e${e}_r1e-3
      [ -s data/glass_$out.data ] && { echo "skip $out" >&2; continue; }
      echo "cd $PWD && $L -in in.rough_cool -var tag $tag -var eps $e -var rate 1e-3 -var seed $((11111*s)) -log logs/log.$out -screen none"
    done; done; done
  fi
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python analyze_rough.py ; python rough_layers.py"
