#!/bin/bash
# Phase 44 (Track E): the Zhang-Douglas-Starr test. Two parts in one queue (longest first). Don't start a second copy.
#   E  energy: rough eps 0.5 / 0.78 / 1.0 / 1.3 / 2.0 x h3 / h4 / h6 / h10, seeds 1-12, q 1e-3, dt 0.01 / skin 0.5 / nev 50
#              (eps 1.3 h3/h4/h6 come from Phase 43, not rerun; h3 on 0.5/0.78 and h4 on 0.5 dewet, so not run) + free h10 seeds 1-12 (free h6 from Phase 43).
#   D  motion: h6 on eps 0.5 / 0.78 / 1.0 / 1.3 / 2.0, seeds 1-6, isothermal tau_alpha at T 0.40-0.58 (Phase 41 D input, dt 0.005).
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; K="-var dt 0.01 -var skin 0.5 -var nev 50"
P="-var nrel 40000 -var neq 100000 -var B 100000 -var nblk 2"
src() { case $1 in h3) echo ../phase40-thin3/data/equil_h3_s$2.data;; h4) echo ../phase26-thinner/data/equil_h4_s$2.data;;
  h6) [ $2 -le 6 ] && echo ../phase03-films/data/equil_h6_s$2.data || echo ../phase21-thin-stats/data/equil_h6_s$2.data;;
  h10) [ $2 -le 6 ] && echo ../phase03-films/data/equil_h10_s$2.data || echo ../phase23-frozen/data/equil_h10_s$2.data;; esac; }
jobs() {
  for T in 0.40 0.43 0.46 0.49 0.52 0.55 0.58; do for e in 0.5 0.78 1.0 1.3 2.0; do for s in $(seq 1 6); do
    o=a_h6_e${e}_s${s}_T$T
    [ -s data/final_$o.data ] || echo "cd $PWD && $L -in in.alpha -var tag h6_s$s -var src $(src h6 $s) -var d 0 -var eps $e -var T $T -var seed $((11111*s)) $P -var out $o -log logs/log.$o -screen none"
  done; done; done
  for H in h10 h6 h4 h3; do for e in 0.5 0.78 1.0 1.3 2.0; do for s in $(seq 1 12); do
    [ $e = 1.3 ] && [ $H != h10 ] && continue
    case $H:$e in h3:0.5|h3:0.78|h4:0.5) continue;; esac   # dewet in the smoke (eps 0.5) / Phase 26 (3 sigma on 0.78)
    [ -s data/glass_${H}_s${s}_e${e}_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag ${H}_s$s -var src $(src $H $s) -var eps $e -var rate 1e-3 -var seed $((11111*s)) $K -log logs/log.${H}_s${s}_e$e -screen none"
  done; done; done
  for s in $(seq 1 12); do [ -s data/glass_free_h10_s${s}_r1e-3.data ] || echo "cd $PWD && $L -in in.free_cool -var tag h10_s$s -var src $(src h10 $s) -var out free_h10_s${s}_r1e-3 -var rate 1e-3 -var seed $((11111*s)) $K -log logs/log.free_h10_s$s -screen none"; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 44 start $(date): $(jobs | wc -l) jobs" > logs/run_zds44.out
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python zds44.py" >> logs/run_zds44.out
