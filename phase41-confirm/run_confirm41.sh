#!/bin/bash
# Phase 41: confirmation of Phase 40's above-bulk thin films on rough eps 1.3 (all N = 50, Phase 28/36 inputs unchanged).
#   A  box:     fresh h3 / h4 films in a 60x60 box (build seed 4100+s, wall equil 500k steps), seeds 1-8, eps 1.3, q 1e-3
#   B  rate:    Phase 40 h3 / Phase 26 h4 equils, seeds 1-12, eps 1.3, q 3e-4 (paired with Phase 40's q 1e-3 runs)
#   C  eps 2.0: same films, seeds 1-24, eps 2.0, q 1e-3 (paired with Phase 40's eps 1.3 runs)
#   D  motion:  same films, seeds 1-6, eps 1.3, isothermal tau_alpha runs (Phase 36 in.alpha schedule), T 0.43-0.58
# One queue, longest jobs first. Skips finished jobs. Don't start a second copy (check pgrep -c -x lmp).
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; P="-var nrel 40000 -var neq 100000 -var B 100000 -var nblk 2"
src() { [ $1 = h4 ] && echo ../phase26-thinner/data/equil_$1_s$2.data || echo ../phase40-thin3/data/equil_$1_s$2.data; }
jobs() {
  for H in 4 3; do for s in $(seq 1 8); do t=L60_h${H}_s$s
    [ -s data/glass_${t}_e1.3_r1e-3.data ] || echo "cd $PWD && { [ -s data/equil_$t.data ] || { python build_film.py --h $H --Lxy 60 --seed $((4100+s)) -o data/film_$t.data > /dev/null && $L -in in.film_equil -var tag $t -var seed $((9028+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none; }; } && $L -in in.rough_cool -var tag $t -var eps 1.3 -var rate 1e-3 -var seed $((11111*s)) -log logs/log.rough_$t -screen none"
  done; done
  for T in 0.43 0.46 0.49 0.52 0.55 0.58; do for H in h4 h3; do for s in $(seq 1 6); do o=rough_${H}_s${s}_T$T
    [ -s data/final_$o.data ] || echo "cd $PWD && $L -in in.alpha -var tag ${H}_s$s -var src $(src $H $s) -var d 0 -var eps 1.3 -var T $T -var seed $((11111*s)) $P -var out $o -log logs/log.$o -screen none"
  done; done; done
  for H in h4 h3; do for s in $(seq 1 12); do
    [ -s data/glass_${H}_s${s}_e1.3_r3e-4.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag ${H}_s$s -var src $(src $H $s) -var eps 1.3 -var rate 3e-4 -var seed $((11111*s)) -log logs/log.rate_${H}_s$s -screen none"
  done; done
  for H in h4 h3; do for s in $(seq 1 24); do
    [ -s data/glass_${H}_s${s}_e2.0_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag ${H}_s$s -var src $(src $H $s) -var eps 2.0 -var rate 1e-3 -var seed $((11111*s)) -log logs/log.e2_${H}_s$s -screen none"
  done; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 41 start $(date): $(jobs | wc -l) jobs"
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python confirm41.py"
