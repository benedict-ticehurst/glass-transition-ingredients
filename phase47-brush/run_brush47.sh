#!/bin/bash
# Phase 47 (Track E): a film over end-tethered brushes. Don't start a second copy.
# One job per (Ng, seed): build -> WCA equilibration at T = 1 (2e6 steps, dt 0.01, anchors fixed) -> cool with brush mobile -> cool with brush frozen.
# Plus 12 control coolings (plain h6 films, same sources as Phase 44) through the same input. q 1e-3, dt 0.01 / skin 0.5 / nev 50.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; K="-var dt 0.01 -var skin 0.5 -var nev 50 -var rate 1e-3"
declare -A SG=([10]=0.2 [20]=0.1 [50]=0.04 [100]=0.02)
h6() { [ $1 -le 6 ] && echo ../phase03-films/data/equil_h6_s$1.data || echo ../phase21-thin-stats/data/equil_h6_s$1.data; }
jobs() {
  for g in 100 50 20 10; do for s in $(seq 1 12); do
    t=g${g}_s$s; c=""
    [ -s data/equil_$t.data ] || c="{ [ -s data/brush_$t.data ] || python build_brush.py --Ng $g --sg ${SG[$g]} --seed $s -o data/brush_$t.data > /dev/null; } && $L -in in.brush_equil -var tag $t -var seed $((4928+s)) -var nsteps 2000000 -log logs/log.equil_$t -screen none"
    for k in m f; do f=0; [ $k = f ] && f=1
      [ -s data/glass_${t}_$k.data ] || c="${c:+$c && }$L -in in.brush_cool -var src data/equil_$t.data -var out ${t}_$k -var frz $f -var seed $((11111*s)) $K -log logs/log.${t}_$k -screen none"
    done
    [ -n "$c" ] && echo "cd $PWD && $c"
  done; done
  for s in $(seq 1 12); do [ -s data/glass_ctl_s$s.data ] || echo "cd $PWD && $L -in in.brush_cool -var src $(h6 $s) -var xt 3 -var out ctl_s$s -var frz 0 -var seed $((11111*s)) $K -log logs/log.ctl_s$s -screen none"; done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 47 start $(date): $(jobs | wc -l) jobs" > logs/run_brush47.out
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python brush47.py" >> logs/run_brush47.out
