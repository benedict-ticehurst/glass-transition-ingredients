"""Phase 12: does a slab-thickness curve have a real kink, or is it smoothly curved?

For each system and slab (8 equal-count slabs, as ../phase10-local-tg/local_tg.py) and for the
global h_eff, compare on the seed-averaged curve (T <= TMAX):
  hinge     : a + b (T - Tb) + c max(T - Tb, 0)   (4 parameters incl. Tb)
  quadratic+: a + b T + c T^2 + d T^3            (4 parameters, smooth)
R = SSE_smooth / SSE_hinge. A glass transition (sharp change of slope within ~0.05) gives R >> 1
(bulk / film h(T): see the 'global' rows). R ~ 1 means the data are a smooth curve and the hinge
position is arbitrary (set by noise). The same test per seed gives the fraction of seeds with R > 2.
Usage: python model_check.py [--dir ../phase10-local-tg] [--rate 1e-3] [--tmax 0.8]
"""
import argparse
import glob
import os
import re
from collections import defaultdict

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--dir", default="../phase10-local-tg")
ap.add_argument("--rate", default="1e-3")
ap.add_argument("--tmax", type=float, default=0.8)
ap.add_argument("--tmin", type=float, default=0.2)
args = ap.parse_args()
NS = 8
TB_GRID = np.linspace(0.25, 0.75, 501)


def hinge(T, y):
    best = (np.inf, None)
    for Tb in TB_GRID:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        sse = np.sum((A @ coef - y) ** 2)
        if sse < best[0]:
            best = (sse, Tb)
    return best


def smooth(T, y):
    A = np.column_stack([np.ones_like(T), T, T ** 2, T ** 3])
    coef = np.linalg.lstsq(A, y, rcond=None)[0]
    return np.sum((A @ coef - y) ** 2)


def frames(path):
    with open(path) as f:
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                step = int(f.readline()); f.readline(); n = int(f.readline())
                for _ in range(4):
                    f.readline()
                col = f.readline().split()[2:].index("z")
                yield step, np.fromiter((float(f.readline().split()[col]) for _ in range(n)), float, n)


def profile(dump, cool):
    c = np.loadtxt(cool, comments="#")
    st, Tc = c[:, 0], c[:, 1]
    rows = []
    for step, z in frames(dump):
        if step > st[-1] or step < st[0] - 2 * (st[1] - st[0]):
            continue
        p = np.array_split(np.sort(z), NS)
        th = [q[-1] - q[0] for q in p]
        th[0] = 2 * (p[1][0] - np.median(p[0]))
        th[-1] = 2 * (np.median(p[-1]) - p[-2][-1])
        rows.append([np.interp(step, st, Tc)] + th)
    a = np.array(rows)
    w = np.round(a[:, 0] / 0.01).astype(int)
    out = np.array([a[w == k].mean(0) for k in np.unique(w)])
    out = out[np.argsort(-out[:, 0])]
    # global h_eff from the cool file on the same T windows
    hT = np.interp(out[:, 0], c[::-1, 1], c[::-1, 2])
    return np.column_stack([out, hT])


runs = defaultdict(list)
for dump in sorted(glob.glob(os.path.join(args.dir, "dumps", f"z_*_r{args.rate}.lammpstrj"))):
    tag = os.path.basename(dump)[2:-len(".lammpstrj")]
    if not os.path.exists(os.path.join(args.dir, "data", f"glass_{tag}.data")):
        continue
    m = re.match(r"(free|smooth|rough)_h\d+_s\d+(?:_e([\d.]+))?_r", tag)
    runs[m.group(1) + (f" {m.group(2)}" if m.group(2) else "")].append(
        profile(dump, os.path.join(args.dir, "data", f"cool_{tag}.dat")))

print(f"q = {args.rate}, fit {args.tmin} <= T <= {args.tmax}.  R = SSE(smooth cubic) / SSE(hinge), same no. of parameters")
print(f"{'system':>12} {'curve':>7} {'R(avg)':>7} {'Tb(avg)':>7}  {'seeds R>2':>9}  per-seed Tb")
for sname in [s for s in ["free", "smooth 2.0", "rough 0.235", "rough 0.78"] if s in runs]:
    rs = runs[sname]
    nw = min(len(r) for r in rs)
    P = np.array([r[:nw] for r in rs])
    T = P[0, :, 0]
    sel = (T <= args.tmax) & (T >= args.tmin)
    for k, name in [(NS + 1, "global")] + [(1 + j, f"slab {j}") for j in range(NS)]:
        y = P[:, :, k]
        sh, tb = hinge(T[sel], y.mean(0)[sel])
        R = smooth(T[sel], y.mean(0)[sel]) / sh
        per = [hinge(T[sel], yy[sel]) for yy in y]
        Rs = [smooth(T[sel], yy[sel]) / h for yy, h in zip(y, [p[0] for p in per])]
        print(f"{sname:>12} {name:>7} {R:7.2f} {tb:7.3f}  {sum(r > 2 for r in Rs):>4}/{len(Rs):<4}  "
              + " ".join(f"{p[1]:.2f}" for p in per))
