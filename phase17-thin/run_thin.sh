#!/bin/bash
# Phase 17: can a strongly adsorbing rough substrate push a THIN film above bulk Tg?
# Stage 1 (in ../phase03-films, its own protocol): build + equilibrate + free-standing cooling for
#   h = 8 seeds 1-6 and h = 6 seeds 4-6 (h = 6 seeds 1-3 exist).
# Stage 2 (here): cooling on the rough substrate (Phase 8/9 input, q = 1e-3):
#   h = 6: eps 0.78 seeds 4-6 (1-3 in ../phase08-rough), eps 1.3 / 2.0 seeds 1-6
#   h = 8: eps 0.78 / 1.3 / 2.0 seeds 1-6          -> 9 + 33 jobs, ~1-1.5 h in total
# Usage: ./run_thin.sh | ./run_thin.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}
L="lmp -sf omp -pk omp 1"
if [ "$1" != "--dry" ]; then
  echo "Stage 1: films (phase03-films)"
  (HS="8" SEEDS="1 2 3 4 5 6" JOBS=9 ../phase03-films/run_films.sh & HS="6" SEEDS="4 5 6" JOBS=3 ../phase03-films/run_films.sh & wait)
fi
cmds() {
  for h in 6 8; do for e in 2.0 1.3 0.78; do for s in 1 2 3 4 5 6; do
    [ $h = 6 ] && [ $e = 0.78 ] && [ $s -le 3 ] && continue
    o=h${h}_s${s}_e${e}_r1e-3
    [ -s data/glass_$o.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag h${h}_s$s -var eps $e -var rate 1e-3 -var seed $((11111*s)) -log logs/log.$o -screen none"
  done; done; done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
echo "Stage 2: rough substrate"
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python thin.py"
