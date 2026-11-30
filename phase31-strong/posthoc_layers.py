"""Post hoc (not pre-registered): is Phase 31's energy-Tg gain at strong adsorption a film-wide shift, or the
adsorbed layer's own (higher-T) freezing pulling a single-hinge fit of the film-average energy upward?
(a) energy Tg by region, from the 1-sigma slab files (slabs counted up from the crystal top; slab 1 includes beads
    inside the rough surface): 'adsorbed' = slabs 1-2, 'body' = slabs >= 3, count-weighted per-bead PE.
    Paired by seed (seeds 1-30) vs eps 0.78 (Phase 28 slab files); pooled hinge, bootstrap over seeds.
    The beads in each region are not fixed: the bead fraction in 'adsorbed' at T = 0.79 and 0.21 is reported.
(b) slope of the pooled film-average PE curve, dE/dT (central differences, 5-point smoothing): where does it drop?
Usage: python posthoc_layers.py"""
import os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
os.chdir(os.path.dirname(os.path.abspath(__file__)))
P28 = "../phase28-energy"
TC = np.round(np.arange(0.21, 0.80, 0.01), 3); GRID_B = np.round(np.arange(0.30, 0.7001, 0.001), 3)
rng = np.random.default_rng(311); NB = 1000
_P = []
for Tb in GRID_B:
    x = TC - Tb; A = np.column_stack([np.ones_like(TC), x, np.maximum(x, 0)]); _P.append(A @ np.linalg.pinv(A))
_P = np.array(_P)
def hp(Y): R = Y[None] - np.einsum("bij,nj->bni", _P, Y); return GRID_B[np.argmin((R ** 2).sum(-1), axis=0)]
def read_lay(f):
    L = open(f).read().splitlines(); i, out = 0, []
    while i < len(L):
        p = L[i].split()
        if len(p) == 3 and not L[i].startswith("#"):
            n = int(p[1]); out.append((int(p[0]), np.array([l.split() for l in L[i + 1:i + 1 + n]], float))); i += n + 1
        else: i += 1
    return out
def region_curves(cool, lay):
    d = np.loadtxt(cool); tmap = dict(zip(d[:, 0].astype(int), d[:, 1])); T, A, B, F = [], [], [], []
    for ts, r in read_lay(lay):
        if ts not in tmap: continue
        c, pe = r[:, 1], r[:, 3]; k = r[:, 0].astype(int)
        a, b = k <= 2, k >= 3
        T.append(tmap[ts]); A.append(np.average(pe[a], weights=c[a])); B.append(np.average(pe[b], weights=c[b])); F.append(c[a].sum() / c.sum())
    T = np.array(T); o = np.argsort(T); f = lambda y: np.interp(TC, T[o], np.array(y)[o])
    return f(A), f(B), f(F)
def files(e, s):
    base = (P28 if e == "0.78" else ".") + f"/data/%s_h6_s{s}_e{e}_r1e-3.dat"
    return base % "cool", base % "lay"
R = {}
for e in ("0.78", "1.3", "2.0"):
    R[e] = [region_curves(*files(e, s)) for s in range(1, 31)]
print("(a) pooled energy Tg by region; paired bootstrap over seeds 1-30 for eps − 0.78")
res = {}
for reg, j in (("adsorbed (slabs 1–2)", 0), ("body (slabs ≥ 3)", 1)):
    Y = {e: np.array([r[j] for r in R[e]]) for e in R}; Y = {e: y - y[:, -1:] for e, y in Y.items()}
    tg = {e: hp(Y[e].mean(0)[None])[0] for e in Y}
    idx = rng.integers(0, 30, (NB, 30)); bt = {e: hp(Y[e][idx].mean(1)) for e in Y}
    line = f"   {reg:22s} " + "  ".join(f"ε{e} {tg[e]:.3f}" for e in Y)
    for e in ("1.3", "2.0"):
        lo, hi = np.percentile(bt[e] - bt["0.78"], [2.5, 97.5]); line += f" | ε{e}−0.78 {tg[e]-tg['0.78']:+.3f} [{lo:+.3f}, {hi:+.3f}]"
        res[(reg, e)] = tg[e] - tg["0.78"]
    print(line)
for e in R:
    F = np.array([r[2] for r in R[e]]).mean(0); print(f"   adsorbed-region bead fraction ε{e}: T 0.79 {F[-1]:.3f} -> T 0.21 {F[0]:.3f}")
print("\n(b) slope dE/dT of the pooled film-average PE (whole film, cooling file), smoothed")
COLS = {"film": 6, "free": 5, "bulk": 5}
def pooled_E(fs, col):
    Ys = []
    for f in fs:
        d = np.loadtxt(f); o = np.argsort(d[:, 1]); Ys.append(np.interp(TC, d[o, 1], d[o, col]))
    return np.mean(Ys, 0)
curves = {f"ε{e}": pooled_E([files(e, s)[0] for s in range(1, 31)], 6) for e in ("0.78", "1.3", "2.0")}
curves["free"] = pooled_E([f"{P28}/data/cool_h6_s{s}.dat" for s in range(7, 31)], 5)
curves["bulk"] = pooled_E([f"../phase29-bulkmelts/data/cool_m{m}_v{v}.dat" for m in range(1, 17) for v in (1, 2)], 5)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for k, y in curves.items():
    g = np.gradient(y, TC); g = np.convolve(g, np.ones(5) / 5, mode="same"); g[:2] = g[-2:] = np.nan
    lo, hi = np.nanmean(g[(TC >= 0.25) & (TC <= 0.33)]), np.nanmean(g[(TC >= 0.65) & (TC <= 0.75)])
    gn = (g - lo) / (hi - lo)                           # 0 = glass slope, 1 = melt slope
    Thalf = TC[np.nanargmin(np.abs(np.where(TC < 0.7, gn, np.nan) - 0.5))]
    print(f"   {k:6s} glass slope {lo:.3f}  melt slope {hi:.3f}  normalised slope reaches 0.5 at T ≈ {Thalf:.2f}")
    ax[0].plot(TC, gn, label=k)
ax[0].axhline(0.5, color="0.6", lw=0.8); ax[0].set_xlabel("T"); ax[0].set_ylabel("normalised dPE/dT (0 glass, 1 melt)"); ax[0].legend(fontsize=8)
ax[0].set_title("(a) where the energy slope changes (pooled)")
labs = list(res); ax[1].barh([f"{r} ε{e}" for r, e in labs], [res[k] for k in labs], color="#c4622d")
ax[1].axvline(0, color="k", lw=0.8); ax[1].set_xlabel("energy Tg gain over ε 0.78 (pooled)"); ax[1].set_title("(b) gain by region")
fig.tight_layout(); fig.savefig("figures/posthoc_layers.png", dpi=130)
