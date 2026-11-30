#!/bin/bash
# Speed-up step 3: KOKKOS-CUDA build (conda env md-gpu, double precision) on the RTX 3060.
# Same workload as bench.sh (h6 film, rough eps 1.3, 25 tau relax at 0.6, q 1e-3 ramp 0.6 -> 0.5), N concurrent processes on one GPU.
# Usage: ./bench_gpu.sh "N:skin:nev:dt ..."   Run only with no other lmp running.
cd "$(dirname "$0")"
G=/home/ticeh/miniforge3/envs/md-gpu/bin/lmp
S=../phase21-thin-stats/data/equil_h6_s10.data
for v in ${1:-1:0.3:10:0.005}; do
  IFS=: read nj sk ne dt <<< "$v"; tag=g_n${nj}_sk${sk}_ne${ne}_dt${dt}
  for j in $(seq 1 $nj); do
    OMP_NUM_THREADS=1 $G -k on g 1 -sf kk -pk kokkos newton on neigh half comm device -in in.rough_cool -var tag ${tag}_$j -var src $S -var eps 1.3 \
       -var rate 1e-3 -var seed $((1000+j)) -var skin $sk -var nev $ne -var dt $dt -var Thi 0.6 -var Tlo 0.5 -var trel 25 -var lay 1 \
       -log bench/log.${tag}_$j -screen bench/scr.${tag}_$j &
  done
  wait
  python - "$tag" <<'PY'
import sys, glob, re, numpy as np
tag = sys.argv[1]; r = []
for f in glob.glob(f"bench/log.{tag}_*"):
    t = open(f).read(); L = re.findall(r"Loop time of ([\d.]+) on \d+ procs for (\d+) steps", t)
    if len(L) < 2: print(tag, "INCOMPLETE", f); continue
    r.append(int(L[-1][1]) / float(L[-1][0]))
dt = float(tag.split("_dt")[1]); sps = np.array(r)
line = f"{tag}: per job {sps.mean():6.1f} steps/s = {sps.mean()*dt:5.2f} tau/s, total {sps.sum()*dt:6.1f} tau/s ({len(r)} jobs)" if r else f"{tag}: FAILED"
print(line); open("logs/bench.out", "a").write(line + "\n")
PY
done
