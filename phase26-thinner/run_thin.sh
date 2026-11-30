#!/bin/bash
# Phase 26: thinner mobile films on a frozen layer vs the same mass on the plain crystal.
# For each plain build thickness H in $HS (mobile mass M = 50*round(0.85*900*H/50)):
#   "under": Phase 25's equilibrated h = 9.5 films (seeds 1-48, 7250 beads), lowest 7250-M beads frozen;
#   "plain": new h = H films (seeds 1-48), Phase 21 protocol on the rough eps 0.78 crystal.
# Usage: ./run_thin.sh | ./run_thin.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
HS=${HS:-"4 4.5"}; SEEDS=${SEEDS:-$(seq 1 48)}; JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
mass() { python -c "print(50*round(0.85*900*$1/50))"; }
stage1() {
  for H in $HS; do for s in $SEEDS; do t=h${H}_s$s
    [ -s data/equil_$t.data ] || echo "cd $PWD && { [ -s data/film_$t.data ] || python build_film.py --h $H --seed $s -o data/film_$t.data > /dev/null; } && $L -in in.film_equil -var tag $t -var seed $((4928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none"
  done; done
}
stage2() {
  for H in $HS; do M=$(mass $H); for s in $SEEDS; do t=h9.5_s$s; o=${t}_m$M
    [ -s data/glass_$o.data ] || echo "cd $PWD && $L -in in.under_cool -var tag $t -var src ../phase25-under/data/equil_$t.data -var out $o -var nfrz $((7250-M)) -var seed $((11111*s)) -log logs/log.under_$o -screen none"
  done; done
  for H in $HS; do for s in $SEEDS; do t=h${H}_s$s
    [ -s data/glass_${t}_e0.78_r1e-3.data ] || echo "cd $PWD && $L -in in.plain_cool -var tag $t -var eps 0.78 -var rate 1e-3 -var seed $((11111*s)) -log logs/log.plain_$t -screen none"
  done; done
}
if [ "$1" = "--dry" ]; then echo "# stage 1"; stage1; echo "# stage 2"; stage2; exit; fi
echo "Stage 1: build + equilibrate ($(stage1 | wc -l) films)"
stage1 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Stage 2: cooling ($(stage2 | wc -l) jobs)"
stage2 | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python thin.py"
