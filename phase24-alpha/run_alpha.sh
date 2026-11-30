#!/bin/bash
# Phase 24: z-resolved alpha relaxation. h = 20 films (Phase 3, seeds 1-6) on the plain rough substrate (eps 0.78).
# d = 0 (crystal only) and d = 4.0 (beads below z = 4 frozen after the T = 1 relax), T = 0.47 ... 0.70.
# Per T: hold neq steps, then nblk origins of B steps (log-spaced dumps). Relax 40k steps at T = 1. Velocity seed 11111*s.
# Usage: ./run_alpha.sh | ./run_alpha.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-$(seq 1 6)}; JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
#        T     neq     B       nblk     (longest first)
PLAN="0.47 200000 300000 2
0.50 100000 200000 2
0.55 60000 100000 3
0.60 40000 60000 3
0.70 20000 40000 3"
cmds() { echo "$PLAN" | while read T neq B nb; do for d in 4.0 0; do for s in $SEEDS; do o=h20_s${s}_d${d}_T$T
  [ -s data/final_$o.data ] || echo "cd $PWD && $L -in in.alpha -var tag h20_s$s -var d $d -var T $T -var seed $((11111*s)) -var nrel 40000 -var neq $neq -var B $B -var nblk $nb -log logs/log.$o -screen none"
done; done; done; }
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds > cmds.txt
echo "Running $(wc -l < cmds.txt) jobs on $JOBS cores"
xargs -P "$JOBS" -I{} sh -c '{}' < cmds.txt
echo "Done. Now: python alpha.py"
