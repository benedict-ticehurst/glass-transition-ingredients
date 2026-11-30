#!/bin/bash
# Phase 22: grafting substrate (in.graft_setup). h = 6 films, seeds 1-30 (1-6 from ../phase03-films, 7-30 from ../phase21-thin-stats).
# Arms per seed (velocity seed 11111*s, as Phase 21, so each is paired with the Phase 21 plain / free film of the same seed):
#   g256_fast : 256 grafting sites, p = 1 every 20 steps (saturates in the melt)
#   g64_fast  :  64 grafting sites, same
#   slow_ref  : 256 sites, activated grafting p1 = $P1, Ea = 2, plain cooling
#   slow_ann  : same, with an anneal of 4000 tau at Ta = 0.52
# 120 jobs (longest first).  Usage: ./run_graft.sh | ./run_graft.sh --dry    Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-$(seq 1 30)}
JOBS=${JOBS:-16}
P1=${P1:-3e-4}
L="lmp -sf omp -pk omp 1"
src() { [ $1 -le 6 ] && echo ../phase03-films/data/equil_h6_s$1.data || echo ../phase21-thin-stats/data/equil_h6_s$1.data; }
job() {  # lbl args...
  local lbl=$1; shift
  [ -s data/glass_$lbl.data ] || echo "cd $PWD && $L -in in.graft_cool -var lbl $lbl $* -log logs/log.$lbl -screen none"
}
cmds() {
  for s in $SEEDS; do job h6_s${s}_slow${P1}_ann -var src $(src $s) -var nsite 256 -var p1 $P1 -var Ea 2 -var ta 4000 -var seed $((11111*s)); done
  for s in $SEEDS; do
    job h6_s${s}_slow${P1}_ref -var src $(src $s) -var nsite 256 -var p1 $P1 -var Ea 2 -var ta 0 -var seed $((11111*s))
    job h6_s${s}_g256_fast -var src $(src $s) -var nsite 256 -var p1 1 -var Ea 0 -var nev 20 -var seed $((11111*s))
    job h6_s${s}_g64_fast -var src $(src $s) -var nsite 64 -var p1 1 -var Ea 0 -var nev 20 -var seed $((11111*s))
  done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python graft.py"
