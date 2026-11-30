#!/bin/bash
# Phase 43: rate dependence of film - bulk Tg, all at dt 0.01 / skin 0.5 / sampling every 50 steps (speedup/, validated).
#   films (seeds 1-12, velocity seed 11111*s): h3 rough eps 1.3 (Phase 40 equils), h4 rough eps 1.3 (Phase 26),
#          h6 rough eps 1.3 and h6 free (Phase 3 s1-6 / Phase 21 s7-12)
#   bulk:  Phase 29 melts m1-12, velocity seed 1, fixed-area cooling
#   rates: q = 1e-4, 3e-4, 1e-3, 3e-3 (longest first). 240 jobs, ~6 h. Don't start a second copy (pgrep -c -x lmp).
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; K="-var dt 0.01 -var skin 0.5 -var nev 50"
h6src() { [ $1 -le 6 ] && echo ../phase03-films/data/equil_h6_s$1.data || echo ../phase21-thin-stats/data/equil_h6_s$1.data; }
jobs() {
  for R in 1e-4 3e-4 1e-3 3e-3; do
    for m in $(seq 1 12); do [ -s data/glass_bulk_m${m}_r$R.data ] || echo "cd $PWD && $L -in in.bulk_uniaxial -var seed 1 -var rate $R -var dt 0.01 -var src ../phase29-bulkmelts/data/equil_m$m.data -var out bulk_m${m}_r$R -log logs/log.bulk_m${m}_r$R -screen none"; done
    for s in $(seq 1 12); do
      for H in h6 h4 h3; do
        case $H in h3) src=../phase40-thin3/data/equil_h3_s$s.data;; h4) src=../phase26-thinner/data/equil_h4_s$s.data;; h6) src=$(h6src $s);; esac
        [ -s data/glass_${H}_s${s}_e1.3_r$R.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag ${H}_s$s -var src $src -var eps 1.3 -var rate $R -var seed $((11111*s)) $K -log logs/log.${H}_s${s}_r$R -screen none"
      done
      [ -s data/glass_free_h6_s${s}_r$R.data ] || echo "cd $PWD && $L -in in.free_cool -var tag h6_s$s -var src $(h6src $s) -var out free_h6_s${s}_r$R -var rate $R -var seed $((11111*s)) $K -log logs/log.free_h6_s${s}_r$R -screen none"
    done
  done
}
if [ "$1" = "--dry" ]; then jobs; exit; fi
echo "Phase 43 start $(date): $(jobs | wc -l) jobs" > logs/run_rate43.out
jobs | xargs -P "$JOBS" -I{} sh -c '{}'
echo "Done $(date). Now: python rate43.py" >> logs/run_rate43.out
