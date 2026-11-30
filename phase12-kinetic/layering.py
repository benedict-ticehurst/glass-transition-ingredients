"""Phase 12: structure of the adsorbed layer vs T. Is the slab-0 "Tg" on the rough substrate a site-ordering change?

The first adsorbed layer on the rough FCC(100) substrate (top atoms at z = 0) splits on cooling into
  - a low sub-peak at z ~ 0.65  (beads sitting in substrate hollow sites)
  - a high sub-peak at z ~ 1.05 (beads not in a hollow).
Per T window of 0.01, averaged per seed, this script measures:
  n1      beads per sigma^2 in the first layer (z < Z1 = 1.35, the first minimum)
  f_low   fraction of first-layer beads in the low sub-peak (z < ZL = 0.85)
  med0    median z of the 8-slab slab 0 (as local_tg.py), edge0 = top of slab 0, t0 = 2 (edge0 - med0)
A hinge fit (T <= tmax) of n1(T), f_low(T), med0(T) and t0(T) per seed gives the T of the bend in each.
If the slab-0 'Tg' is the site-ordering change, T(f_low) ~ T(t0) per seed, and both are far above the
dynamic estimate (~0.51, Phase 12 part A).

Data: ../phase10-local-tg (q = 1e-3, z dumps, 9 seeds) and, with --dir ., this folder (q = 3e-4 / 1e-2).
Usage: python layering.py [--dir ../phase10-local-tg] [--rate 1e-3] [--tmax 0.8]
Outputs: table, layering_summary.csv, figures/layering_<rate>.png
"""
import argparse
import glob
import os
import re

import numpy as np
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--dir", default="../phase10-local-tg")
ap.add_argument("--rate", default="1e-3")
ap.add_argument("--tmax", type=float, default=0.8)
ap.add_argument("--sys", default="rough", help="rough (eps 0.78) or smooth (eps 2.0)")
args = ap.parse_args()
Z1, ZL, NS = 1.35, 0.85, 8
TB_GRID = np.linspace(0.25, 0.75, 501)
AREA = 30.0 * 30.0          # lateral box is 30 x 30 (checked from the data file below)
HERE = os.path.dirname(os.path.abspath(__file__))


def hinge_fit(T, y):
    best = None
    for Tb in TB_GRID:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        sse = np.sum((A @ coef - y) ** 2)
        if best is None or sse < best[0]:
            best = (sse, Tb)
    return best[1]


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


def box_area(datafile):
    lx = ly = None
    for line in open(datafile):
        if "xlo xhi" in line:
            a, b = map(float, line.split()[:2]); lx = b - a
        if "ylo yhi" in line:
            a, b = map(float, line.split()[:2]); ly = b - a
            return lx * ly


pat = {"rough": f"z_rough_h20_s*_e0.78_r{args.rate}.lammpstrj", "smooth": f"z_smooth_h20_s*_e2.0_r{args.rate}.lammpstrj"}[args.sys]
files = sorted(glob.glob(os.path.join(args.dir, "dumps", pat)), key=lambda p: int(re.search(r"_s(\d+)_", p).group(1)))
res = {}
for dump in files:
    tag = os.path.basename(dump)[2:-len(".lammpstrj")]
    glass = os.path.join(args.dir, "data", f"glass_{tag}.data")
    if not os.path.exists(glass):
        print(f"skip {tag}: still running"); continue
    area = box_area(glass)
    c = np.loadtxt(os.path.join(args.dir, "data", f"cool_{tag}.dat"), comments="#")
    st, Tc = c[:, 0], c[:, 1]
    rows = []
    for step, z in frames(dump):
        if step > st[-1] or step < st[0] - 2 * (st[1] - st[0]):
            continue
        zs = np.sort(z)
        parts = np.array_split(zs, NS)
        med0, edge0 = np.median(parts[0]), parts[1][0]
        L1 = zs[zs < Z1]
        rows.append([np.interp(step, st, Tc), len(L1) / area, np.mean(L1 < ZL), med0, edge0, 2 * (edge0 - med0)])
    a = np.array(rows)
    w = np.round(a[:, 0] / 0.01).astype(int)
    out = np.array([a[w == k].mean(0) for k in np.unique(w)])
    res[int(re.search(r"_s(\d+)_", tag).group(1))] = out[np.argsort(-out[:, 0])]
if not res:
    raise SystemExit("No finished runs.")

print(f"{args.sys} substrate, q = {args.rate}, {len(res)} seeds; hinge T <= {args.tmax}; first layer z < {Z1}, low sub-peak z < {ZL}")
print(f"{'seed':>4} {'n1(T=1)':>8} {'n1(0.3)':>8} {'f_low(1)':>8} {'f_low(.6)':>9} {'f_low(.3)':>9} "
      f"{'T_bend n1':>9} {'T_bend f_low':>12} {'T_bend med0':>11} {'T_bend t0':>9}")
summ = []
for s, o in sorted(res.items()):
    T = o[:, 0]; sel = T <= args.tmax
    at = lambda col, t: np.interp(t, T[::-1], o[::-1, col])
    tn, tf, tm, tt = (hinge_fit(T[sel], o[sel, col]) for col in (1, 2, 3, 5))
    print(f"{s:4d} {at(1, 0.99):8.3f} {at(1, 0.3):8.3f} {at(2, 0.99):8.3f} {at(2, 0.6):9.3f} {at(2, 0.3):9.3f} "
          f"{tn:9.3f} {tf:12.3f} {tm:11.3f} {tt:9.3f}")
    summ.append((s, tf, tm, tt, tn))
S = np.array(summ)
r = np.corrcoef(S[:, 1], S[:, 3])[0, 1] if len(S) > 2 else np.nan
print(f"mean T_bend: n1 {S[:, 4].mean():.3f} ± {S[:, 4].std(ddof=1) / np.sqrt(len(S)):.3f}   f_low {S[:, 1].mean():.3f} ± {S[:, 1].std(ddof=1) / np.sqrt(len(S)):.3f}   "
      f"med0 {S[:, 2].mean():.3f}   t0 {S[:, 3].mean():.3f} ± {S[:, 3].std(ddof=1) / np.sqrt(len(S)):.3f}"
      f"   corr(T_bend f_low, t0) over seeds = {r:+.2f}")

with open(os.path.join(HERE, "layering_summary.csv"), "a") as f:
    for s, tf, tm, tt, tn in summ:
        f.write(f"{args.sys},{args.rate},{s},{tn:.4f},{tf:.4f},{tm:.4f},{tt:.4f}\n")

# ---- figure: seed-averaged curves ----
nw = min(len(o) for o in res.values())
M = np.mean([o[:nw] for o in res.values()], 0)
fig, ax = plt.subplots(1, 3, figsize=(13, 4))
for o in res.values():
    ax[0].plot(o[:, 0], o[:, 2], color="0.8", lw=0.7)
    ax[2].plot(o[:, 0], o[:, 5], color="0.8", lw=0.7)
ax[0].plot(M[:, 0], M[:, 2], "k-", lw=2); ax[0].set_ylabel(f"fraction of layer-1 beads at z < {ZL} (hollow sites)")
ax[1].plot(M[:, 0], M[:, 1], "k-", lw=2); ax[1].set_ylabel("layer-1 beads per σ²")
ax[2].plot(M[:, 0], M[:, 5], "k-", lw=2); ax[2].set_ylabel("slab-0 thickness t0 (σ)")
for a in ax:
    a.set_xlabel("T"); a.axvline(0.466, color="tab:red", lw=0.8)
fig.suptitle(f"Adsorbed layer structure on cooling: {args.sys} substrate, q = {args.rate} (red: bulk Tg)")
fig.tight_layout()
os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
fig.savefig(os.path.join(HERE, "figures", f"layering_{args.sys}_{args.rate}.png"), dpi=200)
print(f"Saved figures/layering_{args.sys}_{args.rate}.png")
