#!/bin/bash
# Phase 49: smooth strongly attractive walls (9-3, epsw 2.0 / 3.70 / 6.36 = rough eps 0.78 / 1.3 / 2.0 by E_ad per area at T = 1).
# Don't start a second copy (check: pgrep -c -x lmp).
#   D  motion: h6, seeds 1-6, isothermal tau_alpha at T 0.40-0.58 (Phase 44 D protocol, dt 0.005), 126 runs
#   E  energy: h3 / h4 / h6, seeds 1-12, q 1e-3, dt 0.01 / skin 0.5 / nev 50 (Phase 43/44 settings), 108 runs
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; K="-var dt 0.01 -var skin 0.5 -var nev 50"
P="-var nrel 40000 -var neq 100000 -var B 100000 -var nblk 2"
src() { case $1 in h3) echo ../phase40-thin3/data/equil_h3_s$2.data;; h4) echo ../phase26-thinner/data/equil_h4_s$2.data;;
  h6) [ $2 -le 6 ] && echo ../phase03-films/data/equil_h6_s$2.data || echo ../phase21-thin-stats/data/equil_h6_s$2.data;; esac; }
jobs() {
  for T in 0.40 0.43 0.46 0.49 0.52 0.55 0.58; do for w in 2.0 3.70 6.36; do for s in $(seq 1 6); do
    o=a_h6_w${w}_s${s}_T$T
    [ -s data/final_$o.data ] || echo "cd $PWD && $L -in in.alpha -var tag h6_s$s -var src $(src h6 $s) -var epsw $w -var T $T -var seed $((11111*s)) $P -var out $o -log logs/log.$o -screen none"
  done; done; done
  for H in h6 h4 h3; do for w in 2.0 3.70 6.36; do for s in $(seq 1 12); do
    [ -s data/glass_${H}_s${s}_w${w}_r1e-3.data ] || echo "cd $PWD && $L -in in.smooth_cool -var tag ${H}_s$s -var src $(src $H $s) -var epsw $w -var rate 1e-3 -var seed $((11111*s)) $K -log logs/log.${H}_s${s}_w$w -screen none"
  done; done; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 49 start $(date): $(jobs | wc -l) jobs" > logs/run_smooth49.out
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python smooth49.py" >> logs/run_smooth49.out
