#!/bin/bash
# Phase 50: films at experimental thickness on the rough ε 1.3 crystal, energy cooling at q 1e-3 and 1e-4 (dt 0.01, skin 0.5, nev 50,
# Phase 43/44 protocol; only change: 120 layer slabs). Bulk reference = Phase 43 melts at the same q (not rerun).
#   h80: 6 NEW films (build seed 80000+s, Langevin seed 7000+s, Phase 3 protocol, 500k steps), 61200 beads ≈ 64σ glass
#   h40: 8 NEW films (build seed 40000+s, Langevin seed 7100+s),                                 30600 beads ≈ 32σ glass
#   h20: Phase 34 films s101-112 (15300 beads ≈ 17σ);  h10: Phase 3 s1-6 / Phase 23 s7-12, q 1e-4 only (1e-3 = Phase 44)
#   velocity seed 11111*s throughout. 70 jobs, ≈ 14-15 h; the h80 q 1e-4 chains are the critical path.
# Don't start a second copy (pgrep -c -x lmp).
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; K="-var dt 0.01 -var skin 0.5 -var nev 50 -var nlay 120"
cool() {  # tag src rate seed
  [ -s data/glass_$1_e1.3_r$3.data ] || echo "$L -in in.rough_cool -var tag $1 -var src $2 -var eps 1.3 -var rate $3 -var seed $4 $K -log logs/log.$1_r$3 -screen none"; }
build() { # tag H buildseed langevinseed
  [ -s data/equil_$1.data ] || echo "{ [ -s data/film_$1.data ] || python ../phase03-films/build_film.py --h $2 --Lxy 30 --seed $3 -o data/film_$1.data > /dev/null; } && $L -in ../phase03-films/in.film_equil -var tag $1 -var seed $4 -var nsteps 500000 -log logs/log.equil_$1 -screen none"; }
waitfor() { echo "until grep -q 'Total wall time' logs/log.equil_$1 2>/dev/null || [ -s data/equil_$1.data -a ! -e logs/log.equil_$1 ]; do sleep 120; done"; }
chain() { local a=() x; for x in "$@"; do [ -n "$x" ] && a+=("$x"); done; [ ${#a[@]} -gt 0 ] && { local IFS='&'; echo "cd $PWD && $(printf '%s && ' "${a[@]}" | sed 's/ && $//')"; }; }
h10src() { [ $1 -le 6 ] && echo ../phase03-films/data/equil_h10_s$1.data || echo ../phase23-frozen/data/equil_h10_s$1.data; }
jobs() {
  for s in $(seq 1 6); do t=h80_s$s; chain "$(build $t 80 $((80000+s)) $((7000+s)))" "$(cool $t data/equil_$t.data 1e-4 $((11111*s)))"; done
  for s in $(seq 1 8); do t=h40_s$s; chain "$(build $t 40 $((40000+s)) $((7100+s)))" "$(cool $t data/equil_$t.data 1e-4 $((11111*s)))"; done
  for s in $(seq 101 112); do chain "$(cool h20_s$s ../phase34-confirm/data/equil_h20_s$s.data 1e-4 $((11111*s)))"; done
  for s in $(seq 1 12); do chain "$(cool h10_s$s $(h10src $s) 1e-4 $((11111*s)))"; done
  for s in $(seq 101 112); do chain "$(cool h20_s$s ../phase34-confirm/data/equil_h20_s$s.data 1e-3 $((11111*s)))"; done
  for s in $(seq 1 8); do t=h40_s$s; x=$(cool $t data/equil_$t.data 1e-3 $((11111*s))); [ -n "$x" ] && chain "$(waitfor $t)" "$x"; done
  for s in $(seq 1 6); do t=h80_s$s; x=$(cool $t data/equil_$t.data 1e-3 $((11111*s))); [ -n "$x" ] && chain "$(waitfor $t)" "$x"; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 50 start $(date): $(jobs | wc -l) jobs" > logs/run_thick50.out
jobs | xargs -P "$JOBS" -d '\n' -I{} sh -c '{}'
echo "Done $(date). Now: python thick50.py" >> logs/run_thick50.out
