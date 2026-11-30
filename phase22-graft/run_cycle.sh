#!/bin/bash
# Phase 22 post hoc: reheat-cool cycles (0.2 -> 0.80 -> 0.2, grafting off) of the activated-grafting glasses, ann and ref,
# seeds 1-30 (60 jobs, ~1 h).  Usage: ./run_cycle.sh | --dry.   Don't start a second copy while one runs.
cd "$(dirname "$0")"
P1=${P1:-3e-4}; JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"
cmds() { for s in $(seq 1 30); do for k in ann ref; do c=cyc_s${s}_${k}_Tr0.80
  [ -s data/glass_$c.data ] || echo "cd $PWD && $L -in in.graft_cycle -var src data/glass_h6_s${s}_slow${P1}_${k}.data -var lbl $c -log logs/log.$c -screen none"
done; done; }
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python graft.py --p1 3e-4"
