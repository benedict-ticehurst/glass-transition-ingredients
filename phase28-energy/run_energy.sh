#!/bin/bash
# Phase 28: Tg by thickness AND by energy in the same runs (+ pair-energy split and 1-sigma layer profiles of PE).
#   free + rough eps 0.78 films: h20 seeds 1-9, h10 seeds 1-12, h6 seeds 7-30 (free) / 1-48 (rough);
#   Phase 25's 5 sigma frozen-layer films (h9.5, lowest 2650 beads frozen, 4600 mobile), seeds 1-48;
#   18 fixed-area bulk seeds. All from the original saved states with the original velocity seeds (11111*s).
# Usage: ./run_energy.sh | ./run_energy.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"
src() { case $1 in
  h6)  if [ $2 -le 6 ]; then echo ../phase03-films/data/equil_h6_s$2.data; elif [ $2 -le 30 ]; then echo ../phase21-thin-stats/data/equil_h6_s$2.data; else echo ../phase25-under/data/equil_h6_s$2.data; fi;;
  h10) [ $2 -le 6 ] && echo ../phase03-films/data/equil_h10_s$2.data || echo ../phase23-frozen/data/equil_h10_s$2.data;;
  h20) echo ../phase03-films/data/equil_h20_s$2.data;; esac; }
rough() { t=$1_s$2; [ -s data/glass_${t}_e0.78_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag $t -var src $(src $1 $2) -var eps 0.78 -var rate 1e-3 -var seed $((11111*$2)) -log logs/log.rough_$t -screen none"; }
free()  { t=$1_s$2; [ -s data/glass_$t.data ] || echo "cd $PWD && $L -in in.free_cool -var tag $t -var src $(src $1 $2) -var rate 1e-3 -var seed $((11111*$2)) -log logs/log.free_$t -screen none"; }
jobs() {
  for s in $(seq 1 9); do rough h20 $s; free h20 $s; done
  for s in $(seq 1 48); do o=h9.5_s${s}_m4600
    [ -s data/glass_$o.data ] || echo "cd $PWD && $L -in in.under_cool -var tag h9.5_s$s -var src ../phase25-under/data/equil_h9.5_s$s.data -var out $o -var nfrz 2650 -var seed $((11111*s)) -log logs/log.under_$o -screen none"
  done
  for s in $(seq 1 12); do rough h10 $s; free h10 $s; done
  for s in $(seq 1 18); do [ -s data/glass_bulkuni_s$s.data ] || echo "cd $PWD && $L -in in.bulk_uniaxial -var seed $s -log logs/log.bulkuni_s$s -screen none"; done
  for s in $(seq 1 48); do rough h6 $s; [ $s -ge 7 ] && [ $s -le 30 ] && free h6 $s; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Cooling ($(jobs | wc -l) jobs)"
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python energy.py"
