"""Phase 10: layer-resolved Tg across h = 20 films (free-standing, smooth and rough substrates).

Method: each dump frame (bead z only, 5 frames per dT = 0.01 window) is split into NS slabs
of EQUAL bead count by z-rank (slab 0 = bottom: substrate side for supported films).
Slab thickness: inner slabs = distance between their edges (z-quantiles); the two outer
slabs = 2 x (inner edge - median bead), which equals the width for uniform density but is
robust to stray beads at the surface (sqrt(12 var) there was 8-10x noisier: tested).
Each slab is a "local dilatometer".
t_k(T) is averaged in T windows of 0.01 and hinge-fitted (T <= 0.8) -> local Tg_k.
T at each frame comes from the cooling file (step -> T interpolation).

Checks built in:
  - global Tg from the cool file must reproduce Phases 3/6/8 (same seeds, same protocol)
  - in a free-standing film the profile must be symmetric (slab k vs NS-1-k)

Outputs: table, local_tg_summary.csv, figures/local_tg.png
Usage: python local_tg.py [--ns 8] [--seeds ...] [--tmax 0.8] [--rate 1e-3]   (run from the folder that holds data/ dumps/ figures/)
"""
import argparse
import glob
import re
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt

FIT_TMAX = 0.8
TB_GRID = np.linspace(0.25, 0.75, 501)     # widened from 0.70 (Phase 11): a hinge at the edge = failed fit
EDGE = 0.745
TG_BULK = 0.466                     # fixed-area bulk control (Phase 3)
ap = argparse.ArgumentParser()
ap.add_argument("--ns", type=int, default=8, help="number of equal-count slabs")
ap.add_argument("--seeds", type=int, nargs="*", default=None, help="only these seeds (e.g. 4 5 6 7 8 9)")
ap.add_argument("--tmax", type=float, default=0.8, help="upper T of the hinge fit")
ap.add_argument("--rate", default="1e-3", help="cooling rate tag (Phase 12 runs 3e-4 and 1e-2 from its own folder)")
args = ap.parse_args()
NS = args.ns
FIT_TMAX = args.tmax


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


def read_z(path):
    """Yield (step, z array) for each frame of an 'id z' or 'id x y z' dump (z = last column)."""
    with open(path) as f:
        while True:
            line = f.readline()
            if not line:
                return
            if line.startswith("ITEM: TIMESTEP"):
                step = int(f.readline())
                f.readline(); n = int(f.readline())
                for _ in range(4):
                    f.readline()
                col = f.readline().split()[2:].index("z")
                z = np.fromiter((float(f.readline().split()[col]) for _ in range(n)), float, n)
                yield step, z


def slab_profile(dump, cool):
    c = np.loadtxt(cool, comments="#")
    steps, T = c[:, 0], c[:, 1]
    rows = []
    for step, z in read_z(dump):
        if step > steps[-1] or step < steps[0] - 2 * (steps[1] - steps[0]):
            continue
        zs = np.sort(z)
        parts = np.array_split(zs, NS)
        th = [p[-1] - p[0] for p in parts]                    # inner slabs: edge to edge
        th[0] = 2 * (parts[1][0] - np.median(parts[0]))       # outer slabs: robust, from the median
        th[-1] = 2 * (np.median(parts[-1]) - parts[-2][-1])   # (sqrt(12 var) is ruined by stray beads)
        rows.append([np.interp(step, steps, T)] + th + [p.mean() for p in parts])
    a = np.array(rows)
    # average in windows of dT = 0.01
    win = np.round(a[:, 0] / 0.01).astype(int)
    out = np.array([a[win == w].mean(axis=0) for w in np.unique(win)])
    out = out[np.argsort(-out[:, 0])]
    sel = c[:, 1] <= FIT_TMAX
    tg_global = hinge_fit(c[sel, 1], c[sel, 2])
    return out, tg_global


runs = defaultdict(list)            # system -> list of (profile, tg_global, tag)
for dump in sorted(glob.glob(f"dumps/z_*_r{args.rate}.lammpstrj")):
    tag = dump.split("/")[-1][2:-len(".lammpstrj")]
    if not glob.glob(f"data/glass_{tag}.data"):
        print(f"skip {tag}: still running")
        continue
    if args.seeds and int(re.search(r"_s(\d+)_", tag).group(1)) not in args.seeds:
        continue
    m = re.match(r"(free|smooth|rough)_h\d+_s\d+(?:_e([\d.]+))?_r", tag)
    system = m.group(1) + (f" ε={m.group(2)}" if m.group(2) else "")
    prof, tgg = slab_profile(dump, f"data/cool_{tag}.dat")
    runs[system].append((prof, tgg, tag))
for v in runs.values():
    v.sort(key=lambda r: int(re.search(r"_s(\d+)_", r[2]).group(1)))   # pair by seed
if not runs:
    raise SystemExit("No finished runs yet.")

order = [s for s in ["free", "smooth ε=2.0", "rough ε=0.235", "rough ε=0.78"] if s in runs]
rng = np.random.default_rng(0)
summary = []
seedtg = {}                         # (system, slab) -> {seed: Tg}
print(f"seeds: {args.seeds or 'all'}   hinge T <= {FIT_TMAX}   (* = fit at the grid edge, i.e. failed)")
print(f"{NS} equal-count slabs; slab 0 = bottom (substrate side). Tg_bulk (fixed area) = {TG_BULK}")
for sname in order:
    rs = runs[sname]
    print(f"\n== {sname}  ({len(rs)} seeds)  global Tg per seed: "
          + " ".join(f"{r[1]:.3f}" for r in rs) + f"  mean {np.mean([r[1] for r in rs]):.3f}")
    nw = min(len(r[0]) for r in rs)
    P = np.array([r[0][:nw] for r in rs])                     # seed, window, cols
    T = P[0, :, 0]
    sel = T <= FIT_TMAX
    print(f"  {'slab':>4} {'<z>':>6} {'t(T=0.44)':>9} {'Tg_local':>8} {'±boot':>6} {'dTg':>7}   per-seed")
    for k in range(NS):
        t_k = P[:, :, 1 + k]
        zmid = P[:, :, 1 + NS + k].mean()
        tg_seed = [hinge_fit(T[sel], t_k[i, sel]) for i in range(len(rs))]
        seedtg[(sname, k)] = {int(re.search(r"_s(\d+)_", r[2]).group(1)): x for r, x in zip(rs, tg_seed)}
        # seed-averaged curve (normalised) + bootstrap over seeds
        Y = t_k / t_k[:, [np.argmin(abs(T - 0.3))]]
        tg_avg = hinge_fit(T[sel], Y.mean(0)[sel])
        boot = [hinge_fit(T[sel], Y[rng.integers(0, len(Y), len(Y))].mean(0)[sel]) for _ in range(100)]
        th = np.interp(0.44, T[::-1], t_k.mean(0)[::-1])
        print(f"  {k:4d} {zmid:6.2f} {th:9.2f} {tg_avg:8.3f} {np.std(boot):6.3f} {tg_avg - TG_BULK:+7.3f}   "
              + " ".join(f"{x:.3f}" + ("*" if x >= EDGE else "") for x in tg_seed)
              + f"   median {np.median(tg_seed):.3f}")
        summary.append((sname, k, zmid, th, tg_avg, np.std(boot), np.mean(tg_seed), np.std(tg_seed, ddof=1)))

# ---- paired differences: same seed = same starting film structure ----
# Chain conformations barely relax during one cooling run, so much of the seed-to-seed
# scatter is structural and common to all systems built from that film. Pairing cancels it.
paired = {}
if "free" in runs:
    print("\nPaired by seed: Tg_k(system) - Tg_k(free), mean ± sem over seeds")
    print(f"  {'slab':>4} " + " ".join(f"{s:>23}" for s in order if s != "free")
          + "   (k/n+ = seeds with a positive difference)")
    for k in range(NS):
        cells = []
        for sname in order:
            if sname == "free":
                continue
            a, b = seedtg[(sname, k)], seedtg[("free", k)]
            d = np.array([a[i] - b[i] for i in a if i in b])
            m, e = d.mean(), (d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan)
            paired[(sname, k)] = (m, e, len(d))
            cells.append(f"{m:+.3f}±{e:.3f} ({np.sum(d > 0)}/{len(d)}+)")
        print(f"  {k:4d} " + " ".join(f"{c:>23}" for c in cells))
    # symmetry check of the free-standing film: slab k vs NS-1-k
    f = [r for r in summary if r[0] == "free"]
    asym = [f[k][4] - f[NS - 1 - k][4] for k in range(NS // 2)]
    print("Free-film symmetry check, Tg(slab k) - Tg(slab NS-1-k): " + " ".join(f"{a:+.3f}" for a in asym)
          + "  (should be ~0 within the errors)")

with open("local_tg_summary.csv", "w") as out:
    out.write("system,slab,z_mean,thickness_T044,Tg_seedavg,boot_err,Tg_mean_of_seeds,sd_seeds\n")
    for r in summary:
        out.write(f"{r[0]},{r[1]},{r[2]:.3f},{r[3]:.3f},{r[4]:.4f},{r[5]:.4f},{r[6]:.4f},{r[7]:.4f}\n")

# ---- figure ----
fig, ax = plt.subplots(figsize=(7.5, 5))
cols = {"free": "k", "smooth ε=2.0": "tab:gray", "rough ε=0.235": "tab:purple", "rough ε=0.78": "tab:green"}
for sname in order:
    S = [r for r in summary if r[0] == sname]
    z = np.array([r[2] for r in S]); z = z - z.min() + (S[0][3] / 2)     # bottom slab centre at t/2
    ax.errorbar(z, [r[4] for r in S], yerr=[r[5] for r in S], fmt="o-", capsize=3,
                color=cols.get(sname, "tab:blue"), label=sname, mfc="none" if sname == "free" else None)
ax.axhline(TG_BULK, color="tab:red", lw=1, label=f"bulk (fixed area) {TG_BULK}")
ax.set_xlabel("slab position (σ from the bottom slab)   [substrate ← → free surface]")
ax.set_ylabel("local Tg (hinge fit of slab thickness)")
ax.set_title(f"Layer-resolved Tg, h ≈ 16.5σ, {NS} equal-count slabs")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("figures/local_tg.png", dpi=200)
print("\nSaved figures/local_tg.png and local_tg_summary.csv")
