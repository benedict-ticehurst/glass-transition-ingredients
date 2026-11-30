#!/bin/bash
# Speed-up step 2: is dt = 0.01 safe? Same protocols as the references, timestep doubled (all times fixed in tau).
#   bulk: Phase 29's 16 melts, velocity seed 1, fixed-area cooling q 1e-3   (ref: ../phase29-bulkmelts/data/cool_m*_v1.dat)
#   film: Phase 31's h6 films on rough eps 1.3, seeds 1-24, q 1e-3         (ref: ../phase31-strong/data/cool_h6_s*_e1.3_r1e-3.dat)
# Skin / sampling interval from step 1 via SKIN / NEV (they don't change the dynamics). Don't start a second copy.
cd "$(dirname "$0")"
JOBS=${JOBS:-16}; L="lmp -sf omp -pk omp 1"; SKIN=${SKIN:-0.3}; NEV=${NEV:-10}
echo "dt check start $(date): skin $SKIN nev $NEV" >> logs/run_dt.out
jobs() {
  for s in $(seq 1 24); do
    [ $s -le 6 ] && src=../phase03-films/data/equil_h6_s$s.data || src=../phase21-thin-stats/data/equil_h6_s$s.data
    [ -s data/glass_dt01_h6_s${s}_e1.3_r1e-3.data ] || echo "cd $PWD && $L -in in.rough_cool -var tag dt01_h6_s$s -var src $src -var eps 1.3 -var rate 1e-3 -var seed $((11111*s)) -var dt 0.01 -var skin $SKIN -var nev $NEV -var lay 0 -log logs/log.dt01_h6_s$s -screen none"
  done
  for m in $(seq 1 16); do
    [ -s data/glass_dt01_m${m}_v1.data ] || echo "cd $PWD && $L -in in.bulk_uniaxial -var seed 1 -var src ../phase29-bulkmelts/data/equil_m$m.data -var out dt01_m${m}_v1 -var dt 0.01 -log logs/log.dt01_m$m -screen none"
  done
}
jobs | xargs -P $JOBS -I{} sh -c '{}'
echo "Done $(date). Now: python dtcheck.py" >> logs/run_dt.out
