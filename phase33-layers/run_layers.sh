#!/bin/bash
# Phase 33: depth-resolved energy Tg by bead-count layers. Bit-for-bit reruns of Phase 28's free and rough eps 0.78
#   films (h20 seeds 1-9, h10 seeds 1-12, h6 seeds 7-30; same saved states, same velocity seeds 11111*s), with
#   per-bead window-averaged z and PE dumped every dT = 0.01 window (data/atoms_*.txt, gzipped after each run).
# Usage: ./run_layers.sh | ./run_layers.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"
src() { case $1 in
  h6)  if [ $2 -le 6 ]; then echo ../phase03-films/data/equil_h6_s$2.data; else echo ../phase21-thin-stats/data/equil_h6_s$2.data; fi;;
  h10) [ $2 -le 6 ] && echo ../phase03-films/data/equil_h10_s$2.data || echo ../phase23-frozen/data/equil_h10_s$2.data;;
  h20) echo ../phase03-films/data/equil_h20_s$2.data;; esac; }
rough() { t=$1_s$2; o=${t}_e0.78_r1e-3; [ -s data/atoms_$o.txt.gz ] || echo "cd $PWD && $L -in in.rough_cool -var tag $t -var src $(src $1 $2) -var eps 0.78 -var rate 1e-3 -var seed $((11111*$2)) -log logs/log.rough_$t -screen none && gzip -f data/atoms_$o.txt"; }
free()  { t=$1_s$2; [ -s data/atoms_$t.txt.gz ] || echo "cd $PWD && $L -in in.free_cool -var tag $t -var src $(src $1 $2) -var rate 1e-3 -var seed $((11111*$2)) -log logs/log.free_$t -screen none && gzip -f data/atoms_$t.txt"; }
jobs() {
  for s in $(seq 1 9);  do rough h20 $s; free h20 $s; done
  for s in $(seq 1 12); do rough h10 $s; free h10 $s; done
  for s in $(seq 7 30); do rough h6 $s; free h6 $s; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Cooling ($(jobs | wc -l) jobs) $(date)"
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python layers.py"
