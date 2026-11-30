#!/bin/bash
# Speed-up step 1: neighbour skin x sampling interval, 16 concurrent single-thread copies per variant (the real load).
# Each copy: h6 30-sigma film on rough eps 1.3, 25 tau relax at 0.6 then a q = 1e-3 ramp 0.6 -> 0.5 (20000 steps).
# Timed on the ramp only (second "Loop time" line). Usage: ./bench.sh [variant ...]   variant = skin:nev:njobs:omp[:dt]
cd "$(dirname "$0")"
S=../phase21-thin-stats/data/equil_h6_s10.data
V=${@:-0.3:10:16:1 0.4:10:16:1 0.5:10:16:1 0.3:50:16:1 0.4:50:16:1 0.5:50:16:1 0.3:100:16:1 0.4:100:16:1 0.5:100:16:1}
for v in $V; do
  IFS=: read sk ne nj om dt <<< "$v"; dt=${dt:-0.005}; tag=b_sk${sk}_ne${ne}_j${nj}_o${om}_dt${dt}
  for j in $(seq 1 $nj); do
    lmp -sf omp -pk omp $om -in in.rough_cool -var tag ${tag}_$j -var src $S -var eps 1.3 -var rate 1e-3 -var seed $((1000+j)) \
        -var skin $sk -var nev $ne -var dt $dt -var Thi 0.6 -var Tlo 0.5 -var trel 25 -var lay 1 -log bench/log.${tag}_$j -screen none &
  done
  wait
  python - "$tag" "$nj" <<'PY'
import sys, glob, re, numpy as np
tag, nj = sys.argv[1], int(sys.argv[2]); r = []
for f in glob.glob(f"bench/log.{tag}_*"):
    t = open(f).read(); L = re.findall(r"Loop time of ([\d.]+) on \d+ procs for (\d+) steps", t)
    if len(L) < 2: print(tag, "INCOMPLETE", f); continue
    sec, n = float(L[-1][0]), int(L[-1][1]); seg = t[t.rindex("Loop time"):]
    br = {k: float(m) for k, m in re.findall(r"^(Pair|Neigh|Modify|Comm|Output|Other)\s*\|.*\|\s*([\d.]+)\s*$", seg, re.M)}
    nb = re.search(r"Neighbor list builds = (\d+)", seg); r.append((n / sec, br, int(nb.group(1)) if nb else -1))
sps = np.array([x[0] for x in r]); br = {k: np.mean([x[1].get(k, 0) for x in r]) for k in ("Pair", "Neigh", "Modify", "Comm", "Other")}
dt = float(tag.split("_dt")[1]); line = f"{tag}: per job {sps.mean():6.1f} ± {sps.std():4.1f} steps/s = {sps.mean()*dt:5.2f} tau/s, total {sps.sum()*dt:6.1f} tau/s | " + " ".join(f"{k} {v:.0f}%" for k, v in br.items()) + f" | builds {np.mean([x[2] for x in r]):.0f}"
print(line); open("logs/bench.out", "a").write(line + "\n")
PY
done
echo "bench done $(date)" >> logs/bench.out
