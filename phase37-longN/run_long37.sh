#!/bin/bash
# Phase 37: N = 1000 bulk melts. Don't start a second copy (check pgrep -c -x lmp).
#   Stage A: 4 independent melts (64 chains × 1000, L = 42.2σ): build (seed 3700+m), push-off, 40000τ WCA + double-bridging
#            bond swaps, 4 MPI ranks each; snapshots every 5000τ (data/snap_m<m>_<k>.data, k = 0..8).
#   Stage B: relabel the final snapshot (relabel.py), then 2 fixed-area coolings per melt at q = 1e-3 (in.bulk_uniaxial,
#            velocity seeds 1, 2), 2 ranks each. ≈ 6 h + ≈ 1.5 h on 16 cores.
cd "$(dirname "$0")"
echo "Phase 37 stage A $(date)"
for m in 1 2 3 4; do
  [ -s data/snap_m${m}_8.data ] && continue
  [ -s data/melt_m$m.data ] || python build_melt.py --N 1000 --beads 64000 --seed $((3700+m)) -o data/melt_m$m.data > /dev/null
  mpirun -np 4 lmp -in in.equil_swap -var tag m$m -var seed $m -var nsnap 500000 -var nsnaps 8 -log logs/log.equil_m$m -screen none &
done; wait
echo "Stage A done $(date)"
for m in 1 2 3 4; do [ -s data/equil_N1000_m$m.data ] || python relabel.py data/snap_m${m}_8.data data/equil_N1000_m$m.data; done
echo "Phase 37 stage B $(date)"
for m in 1 2 3 4; do for v in 1 2; do
  [ -s data/glass_N1000_m${m}_v$v.data ] && continue
  mpirun -np 2 lmp -in in.bulk_uniaxial -var seed $v -var src data/equil_N1000_m$m.data -var out N1000_m${m}_v$v -log logs/log.cool_m${m}_v$v -screen none &
done; done; wait
echo "Done $(date). Now: python msid37.py; python tg37.py"
