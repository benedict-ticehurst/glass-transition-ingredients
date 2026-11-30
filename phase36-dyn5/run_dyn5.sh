#!/bin/bash
# Phase 36: dynamic local Tg in 5σ films, plus the 1–2σ crossing below Phase 35's grid.
#   A: h20 seeds 1–6 (Phase 3), free + rough ε 0.78, T = 0.37 (12 runs; T 0.40–0.53 reused from Phase 35).
#   B: h6 (5σ) films, 12 seeds (1–6 Phase 3, 31–36 Phase 25), free T 0.37–0.49, rough T 0.37–0.53 (132 runs).
#   Same schedule as Phase 35: relax 200τ at T = 1, cool at q = 1e-3, hold 500τ, 2 time origins of 500τ.
#   144 runs, ≈ 5.5 h on 16 cores. Don't start a second copy (check pgrep -c -x lmp).
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; P="-var nrel 40000 -var neq 100000 -var B 100000 -var nblk 2"
src() { [ $2 = h20 ] && echo ../phase03-films/data/equil_h20_s$1.data && return
        [ $1 -le 6 ] && echo ../phase03-films/data/equil_h6_s$1.data || echo ../phase25-under/data/equil_h6_s$1.data; }
job() {  # kind h s T
  local o=$1_$2_s$3_T$4 f=$(src $3 $2)
  [ -s data/final_$o.data ] && return
  if [ $1 = rough ]; then echo "cd $PWD && $L -in in.alpha -var tag $2_s$3 -var src $f -var d 0 -var T $4 -var seed $((11111*$3)) $P -var out $o -log logs/log.$o -screen none"
  else echo "cd $PWD && $L -in in.alpha_free -var tag $2_s$3 -var src $f -var T $4 -var seed $((11111*$3)) $P -log logs/log.$o -screen none"; fi
}
jobs() {   # longest first: the h20 runs at 0.37
  for s in $(seq 1 6); do job rough h20 $s 0.37; job free h20 $s 0.37; done
  for T in 0.37 0.40 0.43 0.46 0.49 0.53; do for s in $(seq 1 6) $(seq 31 36); do
    job rough h6 $s $T; [ $T = 0.53 ] || job free h6 $s $T; done; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 36 ($(jobs | wc -l) runs) $(date)"
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python dyn5.py"
