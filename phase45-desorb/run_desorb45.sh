#!/bin/bash
# Phase 45 (Track E): desorption of the annealed layer on heating, and first-layer residence times. dt 0.01 / skin 0.5 / nev 50.
#   A: h6 films seeds 1-16 on rough eps 0.78 and 1.0; annealed (4000 tau at 0.52) and reference glass (q 1e-3), each heated
#      0.2 -> 1.2 at qh = 3e-4, 1e-3, 3e-3, 1e-2 (one chain per glass).
#   B: h6 seeds 1-4 on eps 0.78 / 1.3 / 2.0, isothermal at T 0.7-1.2, 2000 tau of first-layer membership (ids every 1 tau).
# Don't start a second copy (pgrep -c -x lmp).
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"
src() { [ $1 -le 6 ] && echo ../phase03-films/data/equil_h6_s$1.data || echo ../phase21-thin-stats/data/equil_h6_s$1.data; }
jobs() {
  for ta in 4000 0; do for e in 0.78 1.0; do for s in $(seq 1 16); do
    o=h6_s${s}_e${e}_t$ta; c="cd $PWD"
    [ -s data/glass_$o.data ] || c="$c && $L -in in.prep45 -var tag h6_s$s -var src $(src $s) -var eps $e -var seed $((11111*s)) -var ta $ta -log logs/log.prep_$o -screen none"
    n=0; for q in 3e-4 1e-3 3e-3 1e-2; do
      [ -s data/heat_${o}_q$q.dat ] && [ "$(grep -c . data/heat_${o}_q$q.dat)" -ge 103 ] && continue
      c="$c && $L -in in.heat45 -var src data/glass_$o.data -var lbl ${o}_q$q -var eps $e -var qh $q -log logs/log.heat_${o}_q$q -screen none"; n=1
    done
    [ $n = 1 ] && echo "$c"
  done; done; done
  for T in 0.7 0.8 0.9 1.0 1.1 1.2; do for e in 0.78 1.3 2.0; do for s in 1 2 3 4; do
    o=h6_s${s}_e${e}_T$T
    [ -s data/rth_$o.dat ] && [ "$(grep -c . data/rth_$o.dat)" -ge 200 ] || echo "cd $PWD && $L -in in.resid45 -var tag h6_s$s -var src $(src $s) -var eps $e -var T $T -var seed $((11111*s)) -log logs/log.res_$o -screen none"
  done; done; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 45 start $(date): $(jobs | wc -l) jobs" > logs/run_desorb45.out
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python desorb45.py" >> logs/run_desorb45.out
