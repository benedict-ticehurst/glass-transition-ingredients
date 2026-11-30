"""Phase 8b: layer-resolved relaxation across a film on the ROUGH (frozen FCC) substrate.

Same analysis as ../phase07-substrate-layers/supp_layers.py (copied), plus an overlay of the
matched SMOOTH-wall profile from Phase 7 (same adsorption energy per area at T = 1):
    rough eps_ps = 0.235  <->  smooth eps_w = 0.5
    rough eps_ps = 0.78   <->  smooth eps_w = 2.0
z = height above the top substrate layer (z = 0), the same origin as the smooth wall.
Outputs: table, rough_layers_summary.csv, figures/rough_layers.png
Usage: python rough_layers.py [--T 0.60 0.55]
"""
import argparse
import glob
import re
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt

Q = 7.0
DT = 0.005
DBIN = 1.5


def read_frames(path):
    with open(path) as f:
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                step = int(f.readline())
                f.readline(); n = int(f.readline())
                for _ in range(5):
                    f.readline()
                d = np.loadtxt([f.readline() for _ in range(n)])
                yield step, d[np.argsort(d[:, 0]), 1:4]


def tau_from(t, fs):
    target = np.exp(-1)
    below = np.where(fs < target)[0]
    below = below[below > 0]
    if len(below) == 0:
        return np.nan
    i = below[0]
    return np.exp(np.interp(target, [fs[i], fs[i - 1]], [np.log(t[i]), np.log(t[i - 1])]))


def block_profile(path, mode):
    """mode 'height': bin by z above the substrate; 'depth': by depth below nearest surface."""
    frames = list(read_frames(path))
    t = np.array([s for s, _ in frames]) * DT
    r0 = frames[0][1]
    z = r0[:, 2]
    if mode == "height":
        x = z
    else:
        h = np.sqrt(12 * z.var())
        x = h / 2 - np.abs(z - z.mean())
    layer = np.clip((x // DBIN).astype(int), 0, None)
    nl = layer.max() + 1
    fs = np.zeros((nl, len(frames)))
    for k, (_, r) in enumerate(frames):
        dr = r - r0
        c = 0.5 * (np.cos(Q * dr[:, 0]) + np.cos(Q * dr[:, 1]))
        fs[:, k] = np.bincount(layer, weights=c, minlength=nl) / np.maximum(np.bincount(layer, minlength=nl), 1)
    zc, ztop = z.mean(), z.mean() + np.sqrt(3 * z.var())        # uniform-slab top
    return t, fs, np.bincount(layer, minlength=nl), ztop


def profile(files, mode):
    blocks = [block_profile(f, mode) for f in files]
    nl = min(b[1].shape[0] for b in blocks)
    nfr = min(len(b[0]) for b in blocks)
    t = blocks[0][0][:nfr]
    fs = np.mean([b[1][:nl, :nfr] for b in blocks], axis=0)
    counts = np.sum([b[2][:nl] for b in blocks], axis=0)
    ztop = np.mean([b[3] for b in blocks])
    tau = np.array([tau_from(t[1:], fs[L, 1:]) for L in range(nl)])
    x = (np.arange(nl) + 0.5) * DBIN
    ok = counts > 0.02 * counts.sum()
    return x[ok], tau[ok], ztop


ap = argparse.ArgumentParser()
ap.add_argument("--T", type=float, nargs="*", default=None, help="only these temperatures, e.g. --T 0.60 0.55")
args = ap.parse_args()

# ---- bulk reference ----
bulk_tau = {}
for line in open("../phase04-layers/layers_summary.csv").readlines()[1:]:
    p = line.strip().split(",")
    bulk_tau[float(p[1])] = float(p[-1])

# ---- supported films ----
runs = defaultdict(list)
for f in sorted(glob.glob("dumps/h*_e*_T*_b*.lammpstrj")):
    runs[re.sub(r"_b\d+\.lammpstrj$", "", f.split("/")[-1])].append(f)
if not runs:
    raise SystemExit("No dumps yet.")

res = {}
for tag, files in sorted(runs.items()):
    m = re.search(r"_e([\d.]+)_T([\d.]+)$", tag)
    e, T = float(m.group(1)), float(m.group(2))
    if args.T and not any(abs(T - x) < 1e-6 for x in args.T):
        continue
    if not glob.glob(f"data/final_{tag}.data"):
        print(f"skip {tag}: still running")
        continue
    res[(e, T)] = profile(files, "height") + (len(files),)

MATCH = {0.235: 0.5, 0.78: 2.0}
smooth = {}
for (e, T) in res:
    es = MATCH.get(e)
    fl = sorted(glob.glob(f"../phase07-substrate-layers/dumps/h20_s1_e{es}_T{T:.2f}_b*.lammpstrj")) if es else []
    if fl:
        smooth[(e, T)] = profile(fl, "height")

free = {}
for T in sorted({T for _, T in res}):
    fl = sorted(glob.glob(f"../phase04-layers/dumps/h20_s1_T{T:.2f}_b*.lammpstrj"))
    if fl:
        free[T] = profile(fl, "depth")

# ---- table ----
rows = []
print(f"{'eps':>6} {'T':>5} {'blk':>3} {'tau_bulk':>8} {'sub/bulk':>9} {'mid/bulk':>9} {'top/bulk':>9} "
      f"{'sub d_half':>10} {'slow(2x) z':>10} {'top d_half':>10}")
for (e, T), (z, tau, ztop, nb) in sorted(res.items()):
    tb = bulk_tau.get(T, np.nan)
    ratio = tau / tb
    sub, top = ratio[0], ratio[-1]
    mid = ratio[np.argmin(abs(z - ztop / 2))]
    # substrate side: height where tau first reaches tau_bulk / 2 (walking up from the substrate)
    slow = np.nan
    i = np.where(ratio >= 0.5)[0]
    if len(i) and i[0] > 0:
        slow = np.interp(0.5, ratio[i[0] - 1:i[0] + 1], z[i[0] - 1:i[0] + 1])
    # slow adsorbed layer: height where tau falls back below 2 x tau_bulk (only if layer 0 is > 2x)
    slow2 = np.nan
    if sub > 2:
        k = np.where(ratio < 2)[0]
        if len(k) and k[0] > 0:
            j0 = k[0]
            slow2 = np.interp(2, [ratio[j0], ratio[j0 - 1]], [z[j0], z[j0 - 1]])
    # free-surface side: depth below ztop where ratio first exceeds 0.5 (walking down from the top)
    depth = ztop - z
    order = np.argsort(depth)
    d_s, r_s = depth[order], ratio[order]
    dh = np.nan
    j = np.where(r_s >= 0.5)[0]
    if len(j) and j[0] > 0:
        dh = np.interp(0.5, r_s[j[0] - 1:j[0] + 1], d_s[j[0] - 1:j[0] + 1])
    print(f"{e:6.3f} {T:5.2f} {nb:3d} {tb:8.2f} {sub:9.2f} {mid:9.2f} {top:9.3f} {slow:10.2f} {slow2:10.2f} {dh:10.2f}")
    rows.append((e, T, tb, sub, mid, top, slow, slow2, dh))
with open("rough_layers_summary.csv", "w") as out:
    out.write("eps_ps,T,tau_bulk,sub_over_bulk,mid_over_bulk,top_over_bulk,sub_d_half,slow2x_height,top_d_half\n")
    for r in rows:
        out.write(",".join(f"{v:.4g}" for v in r) + "\n")

# ---- figure: tau(z)/tau_bulk across the film, one panel per T ----
Ts = sorted({T for _, T in res})
EPS = sorted({e for e, _ in res})
fig, axes = plt.subplots(1, len(Ts), figsize=(4.2 * len(Ts), 4.3), sharey=True)
axes = np.atleast_1d(axes)
cols = dict(zip(EPS, plt.cm.viridis(np.linspace(0.15, 0.85, len(EPS)))))
for ax, T in zip(axes, Ts):
    tb = bulk_tau.get(T, np.nan)
    for e in EPS:
        if (e, T) in res:
            z, tau, ztop, _ = res[(e, T)]
            ax.semilogy(z, tau / tb, "o-", ms=4, color=cols[e], label=f"rough ε_ps = {e}")
        if (e, T) in smooth:
            zs, ts, _ = smooth[(e, T)]
            ax.semilogy(zs, ts / tb, ":", lw=1.5, color=cols[e], label=f"smooth ε_w = {MATCH[e]} (Phase 7)")
    if T in free:
        d, tau, _ = free[T]
        # free-standing film: depth from the nearest surface -> plot one half, with the surface on the right
        zt = res[(EPS[0], T)][2] if (EPS[0], T) in res else d.max() * 2
        ax.semilogy(zt - d, tau / tb, "s--", ms=3, color="k", alpha=0.7, label="free-standing (mirrored half)")
    ax.axhline(1, color="gray", lw=0.8)
    ax.set_title(f"T = {T}")
    ax.set_xlabel("height above substrate z (σ)   [free surface →]")
axes[0].set_ylabel("τ_α(z) / τ_bulk")
axes[0].legend(fontsize=7)
fig.tight_layout()
fig.savefig("figures/rough_layers.png", dpi=200)
print("\nSaved figures/rough_layers.png and rough_layers_summary.csv")
