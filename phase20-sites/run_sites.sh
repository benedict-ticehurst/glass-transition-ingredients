#!/bin/bash
# Phase 20: specific strong sites on the rough substrate. Background eps_ps 0.78; 64 of 512 top-layer atoms are sites
# with eps_site = 3.0 or 6.0. N = 50 films from ../phase03-films (h = 20 and h = 6), seeds 1-6.
# Per (eps_site, seed), h = 20:  ann = cool with anneal at Ta = 0.52 for 4000 tau (+ first-layer dumps) -> cycle to Tr 0.80
#                                ref = plain cooling with probes                                         -> cycle to Tr 0.80
# Per (eps_site, seed), h = 6:   plain cooling (film Tg of a thin film).   36 jobs.
# Usage: ./run_sites.sh | ./run_sites.sh --dry      Don't start a second copy while one runs.
cd "$(dirname "$0")"
SEEDS=${SEEDS:-"1 2 3 4 5 6"}
JOBS=${JOBS:-16}
ES=${ES:-"6.0 3.0"}
L="lmp -sf omp -pk omp 1"
cmds() {
  for s in $SEEDS; do for e in $ES; do
    t=h20_s$s; sd=$((11111*s)); g=data/glass_site_${t}_es${e}_r1e-3_a0.52_t4000.data; c=cyc_es${e}_s${s}_ann_Tr0.80
    [ -s data/glass_$c.data ] && continue
    a="true"; [ -s $g ] || a="$L -in in.site_anneal -var tag $t -var esite $e -var seed $sd -var Ta 0.52 -var ta 4000 -log logs/log.ann_es${e}_s$s -screen none"
    echo "cd $PWD && $a && $L -in in.site_cycle -var src $g -var esite $e -var lbl $c -var Tr 0.80 -log logs/log.$c -screen none"
  done; done
  for s in $SEEDS; do for e in $ES; do
    t=h20_s$s; sd=$((11111*s)); g=data/glass_site_${t}_es${e}_r1e-3.data; c=cyc_es${e}_s${s}_ref_Tr0.80
    [ -s data/glass_$c.data ] && continue
    a="true"; [ -s $g ] || a="$L -in in.site_cool -var tag $t -var esite $e -var rate 1e-3 -var seed $sd -log logs/log.ref_es${e}_s$s -screen none"
    echo "cd $PWD && $a && $L -in in.site_cycle -var src $g -var esite $e -var lbl $c -var Tr 0.80 -log logs/log.$c -screen none"
  done; done
  for s in $SEEDS; do for e in $ES; do
    [ -s data/glass_site_h6_s${s}_es${e}_r1e-3.data ] || echo "cd $PWD && $L -in in.site_cool -var tag h6_s$s -var esite $e -var rate 1e-3 -var seed $((11111*s)) -log logs/log.h6_es${e}_s$s -screen none"
  done; done
}
if [ "$1" = "--dry" ]; then cmds; exit; fi
cmds | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done. Now: python sites.py"
