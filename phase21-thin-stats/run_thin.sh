#!/bin/bash
# Phase 21: resolve the h = 6 film Tg with 24 more seeds (7-30): free-standing, plain rough eps 0.78, sites eps 3.0 / 6.0
# (Phase 20 substrate), plus 12 more fixed-area bulk seeds (7-18). Seeds 1-6 come from Phases 3, 8, 17 and 20.
# Stage 1: build + equilibrate the films (Phase 3 protocol, 500k steps). Stage 2: all cooling runs (q = 1e-3).
# Usage: ./run_thin.sh | ./run_thin.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-$(seq 7 30)}
BSEEDS=${BSEEDS:-$(seq 7 18)}
L="lmp -sf omp -pk omp 1"
stage1() {
  for s in $SEEDS; do t=h6_s$s
    [ -s data/equil_$t.data ] || echo "cd $PWD && { [ -s data/film_$t.data ] || python build_film.py --h 6 --seed $s -o data/film_$t.data > /dev/null; } && $L -in in.film_equil -var tag $t -var seed $((4928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none"
  done
}
stage2() {
  for s in $BSEEDS; do [ -s data/glass_bulkuni_s$s.data ] || echo "cd $PWD && $L -in in.bulk_uniaxial -var seed $s -log logs/log.bulkuni_s$s -screen none"; done
  for s in $SEEDS; do t=h6_s$s; sd=$((11111*s))
    for e in 6.0 3.0; do [ -s data/glass_site_${t}_es${e}_r1e-3.data ] || echo "cd $PWD && $L -in in.site_cool -var tag $t -var esite $e -var rate 1e-3 -var seed $sd -log logs/log.site_${t}_es$e -screen none"; done
    [ -s data/glass_${t}_e0.78_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag $t -var eps 0.78 -var rate 1e-3 -var seed $sd -log logs/log.rough_${t} -screen none"
    [ -s data/glass_$t.data ] || echo "cd $PWD && $L -in in.film_cool -var tag $t -var rate 1e-3 -var seed $sd -log logs/log.free_$t -screen none"
  done
}
if [ "$1" = "--dry" ]; then echo "# stage 1"; stage1; echo "# stage 2"; stage2; exit; fi
echo "Stage 1: build + equilibrate ($(stage1 | wc -l) films)"
stage1 | xargs -P 16 -I{} sh -c '{}'
echo "Stage 2: cooling ($(stage2 | wc -l) jobs)"
stage2 | xargs -P 16 -I{} sh -c '{}'
echo "Done. Now: python thin_stats.py"
