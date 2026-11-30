#!/bin/bash
# Phase 6: supported films. Cool every (substrate strength, thickness, seed) at one rate.
# Usage: ./run_supp.sh
#        EPS="2.0" HS="6 10" SEEDS="1 2" JOBS=4 RATE=1e-3 ./run_supp.sh
#        ./run_supp.sh --dry          (list jobs only)
# Cost (1 core, q = 1e-3): h=6 ~ 7 min, h=10 ~ 12, h=20 ~ 25, h=30 ~ 40 min.
# Needs ../phase03-films/data/equil_h<h>_s<seed>.data. Do NOT start a second copy while one runs.

cd "$(dirname "$0")"
EPS=${EPS:-"0.5 1.0 2.0"}
HS=${HS:-"6 10 15 20 30"}
SEEDS=${SEEDS:-"1 2 3"}
JOBS=${JOBS:-14}
RATE=${RATE:-1e-3}

jobs() {
  for h in $(echo $HS | tr ' ' '\n' | sort -rn); do        # thickest first
    for e in $EPS; do
      for s in $SEEDS; do
        tag=h${h}_s${s}; out=${tag}_e${e}_r${RATE}
        if [ -s data/glass_${out}.data ]; then echo "skip $out (done)" >&2; continue; fi
        if [ ! -s ../phase03-films/data/equil_${tag}.data ]; then echo "skip $out (no Phase 3 film)" >&2; continue; fi
        echo "cd $PWD && lmp -sf omp -pk omp 1 -in in.supp_cool -var tag $tag -var epsw $e -var rate $RATE -var seed $((11111*s)) -log logs/log.${out} -screen none"
      done
    done
  done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python analyze_supp.py"
