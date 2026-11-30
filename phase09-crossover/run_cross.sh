#!/bin/bash
# Phase 9: Tg of h = 10 films on the ROUGH substrate vs adsorption strength eps_ps.
# Inputs are copies of phase08-rough (in.rough_setup, in.rough_cool), q = 1e-3.
#   new strengths eps_ps = 1.0 1.3 1.6 2.0, seeds 1-6
#   + seeds 4-6 at eps_ps = 0.235 and 0.78 (seeds 1-3 are in ../phase08-rough)
# Usage: ./run_cross.sh | ./run_cross.sh --dry | JOBS=8 ./run_cross.sh
# Cost: ~15-25 min per job on 1 core. Don't start a second copy while one runs.
cd "$(dirname "$0")"
H=${H:-10}
JOBS=${JOBS:-8}
jobs() {
  for e in 2.0 1.6 1.3 1.0; do for s in 1 2 3 4 5 6; do echo "$e $s"; done; done
  for e in 0.78 0.235; do for s in 4 5 6; do echo "$e $s"; done; done
}
cmds() {
  jobs | while read e s; do
    tag=h${H}_s$s; out=${tag}_e${e}_r1e-3
    [ -s data/glass_$out.data ] && { echo "skip $out" >&2; continue; }
    echo "cd $PWD && lmp -sf omp -pk omp 1 -in in.rough_cool -var tag $tag -var eps $e -var rate 1e-3 -var seed $((11111*s)) -log logs/log.$out -screen none"
  done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python analyze_cross.py"
