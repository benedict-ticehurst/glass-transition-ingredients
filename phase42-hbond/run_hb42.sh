#!/bin/bash
# Phase 42 (Track C): reversible single site-bead bonds (in.hb_run). h = 6 films on rough eps 0.78 with 256 bond sites,
# seeds 1-8 (1-6 from ../phase03-films, 7-8 from ../phase21-thin-stats; velocity seed 11111*s as Phase 22).
# Arms (pon, poff per 20-step check; lifetime at 0.52 ~ 0.1/(0.37 poff) tau, K = pon/poff):
#   lj       : pon 0 (plain LJ sites, the Phase 15/39 control)
#   k1t1600  : K 1, lifetime ~1600 tau     k1t5400 : K 1, ~5400 tau     k1t21600 : K 1, ~21600 tau
#   k5t5400  : K 5, ~5400 tau              k5t21600: K 5, ~21600 tau
# Each arm: ann (anneal 4000 tau at 0.52) and ref (no anneal), same seeds -> paired. 96 jobs, anneals first.
# Usage: ./run_hb42.sh | ./run_hb42.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-$(seq 1 8)}
JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
src() { [ $1 -le 6 ] && echo ../phase03-films/data/equil_h6_s$1.data || echo ../phase21-thin-stats/data/equil_h6_s$1.data; }
arms="lj:0:1e-4 k1t1600:1.7e-4:1.7e-4 k1t5400:5e-5:5e-5 k1t21600:1.25e-5:1.25e-5 k5t5400:2.5e-4:5e-5 k5t21600:6.25e-5:1.25e-5"
job() {  # lbl args...
  local lbl=$1; shift
  [ -s data/glass_$lbl.data ] || echo "cd $PWD && $L -in in.hb_run -var lbl $lbl $* -log logs/log.$lbl -screen none"
}
cmds() {
  for v in ann ref; do for s in $SEEDS; do for a in $arms; do
    IFS=: read n pon poff <<< "$a"
    ta=$([ $v = ann ] && echo 4000 || echo 0)
    job ${n}_s${s}_$v -var src $(src $s) -var pon $pon -var poff $poff -var ta $ta -var seed $((11111*s))
  done; done; done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
echo "Phase 42 start $(date): $(cmds | wc -l) jobs"
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python hb42.py"
