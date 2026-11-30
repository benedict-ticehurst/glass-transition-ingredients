#!/bin/bash
# Phase 34: confirmation of Phase 33's post hoc layer results on fresh films, with per-bead dumps.
#   h20: 12 NEW films (tag h20_s101-112; build seed 20000+s, Langevin seed 6928+s, Phase 3 protocol, 500k steps),
#        each cooled on the rough eps 0.78 crystal and free-standing.
#   h6:  the 24 equilibrated films not used in Phase 33 (seeds 1-6 from phase3, 31-48 from phase25), rough + free.
#   q = 1e-3, velocity seed 11111*s, Phase 33 inputs (unchanged). ~2.5 h on 16 cores. Don't start a second copy.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"
src6() { [ $1 -le 6 ] && echo ../phase03-films/data/equil_h6_s$1.data || echo ../phase25-under/data/equil_h6_s$1.data; }
rough() { o=$1_e0.78_r1e-3; [ -s data/atoms_$o.txt.gz ] || echo "$L -in in.rough_cool -var tag $1 -var src $2 -var eps 0.78 -var rate 1e-3 -var seed $3 -log logs/log.rough_$1 -screen none && gzip -f data/atoms_$o.txt"; }
free()  { [ -s data/atoms_$1.txt.gz ] || echo "$L -in in.free_cool -var tag $1 -var src $2 -var out $1 -var rate 1e-3 -var seed $3 -log logs/log.free_$1 -screen none && gzip -f data/atoms_$1.txt"; }
stageA() {   # 12 builds + equilibrations first, then the 48 h6 coolings fill the remaining slots
  for s in $(seq 101 112); do t=h20_s$s
    [ -s data/equil_$t.data ] || echo "cd $PWD && { [ -s data/film_$t.data ] || python ../phase03-films/build_film.py --h 20 --Lxy 30 --seed $((20000+s)) -o data/film_$t.data > /dev/null; } && $L -in in.film_equil -var tag $t -var seed $((6928+s)) -var nsteps 500000 -log logs/log.equil_$t -screen none"
  done
  for s in $(seq 1 6) $(seq 31 48); do t=h6_s$s
    x=$(rough $t $(src6 $s) $((11111*s))); [ -n "$x" ] && echo "cd $PWD && $x"
    x=$(free $t $(src6 $s) $((11111*s)));  [ -n "$x" ] && echo "cd $PWD && $x"
  done
}
stageB() {
  for s in $(seq 101 112); do t=h20_s$s; x=$(rough $t data/equil_$t.data $((11111*s))); [ -n "$x" ] && echo "cd $PWD && $x"; done
  for s in $(seq 101 112); do t=h20_s$s; x=$(free $t data/equil_$t.data $((11111*s)));  [ -n "$x" ] && echo "cd $PWD && $x"; done
}
if [ "$1" = "--dry" ]; then echo "# stage A"; stageA; echo "# stage B"; stageB; exit; fi
echo "Stage A: 12 h20 equilibrations + h6 coolings ($(stageA | wc -l) jobs) $(date)"
stageA | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Stage B: h20 coolings ($(stageB | wc -l) jobs) $(date)"
stageB | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python confirm.py"
