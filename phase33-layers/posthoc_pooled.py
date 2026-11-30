"""Phase 33 post hoc (after seeing the per-run fits fail): pooled-curve energy Tg per bead-count layer.
Mean PE curve over runs -> hinge T <= 0.8 (grid 0.30-0.70, step 0.001) and T <= 0.7; bootstrap over runs (1000).
Bulk: the 16 Phase 29 melts treated the same way (mean of each melt's 2 coolings). Rough - free: paired bootstrap
by seed. Also the size of the slope step (dE/dT above minus below Tg) per layer, relative to the interior/bulk.
Usage: python posthoc_pooled.py"""
import glob, os, numpy as np
os.chdir(os.path.dirname(os.path.abspath(__file__)))
rng = np.random.default_rng(331); NB = 1000
TC = np.round(np.arange(0.21, 0.80, 0.01), 3); GRID = np.round(np.arange(0.30, 0.7001, 0.001), 3)
def proj(tmax):
    m = TC <= tmax + 1e-9; T = TC[m]; P = []
    for Tb in GRID:
        x = T - Tb; A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)]); P.append(A @ np.linalg.pinv(A))
    return m, np.array(P)
PJ = {0.8: proj(0.8), 0.7: proj(0.7)}
def hp(Y, tmax=0.8):
    m, P = PJ[tmax]; Y = np.atleast_2d(Y)[:, m]
    R = Y[None] - np.einsum("bij,nj->bni", P, Y); return GRID[np.argmin((R ** 2).sum(-1), axis=0)]
def interp(T, y): o = np.argsort(T); return np.interp(TC, T[o], y[o])
FREE_R = ["L1", "L2", "L3", "int"]; ROUGH_R = ["F1", "F2", "F3", "int", "S2", "S1"]
SEEDS = {"h20": range(1, 10), "h10": range(1, 13), "h6": range(7, 31)}
def load(kind, h):
    out = {}
    for s in SEEDS[h]:
        f = f"data/atoms_{h}_s{s}" + ("_e0.78_r1e-3" if kind == "rough" else "") + ".layers.npz"
        d = np.load(f); out[s] = np.array([interp(d["T"], d["Y"][:, j]) for j in range(d["Y"].shape[1])]), d["CNT"][0]
    return out
B = np.array([np.mean([interp(*np.loadtxt(f"../phase29-bulkmelts/data/cool_m{m}_v{v}.dat", ndmin=2)[:, [1, 5]].T) for v in (1, 2)], 0) for m in range(1, 17)])
bidx = rng.integers(0, 16, (NB, 16))
TB = {t: (hp(B.mean(0), t)[0], hp(B[bidx].mean(1), t)) for t in (0.8, 0.7)}
def step(m):   # slope above vs below: fits on 0.55-0.75 and 0.22-0.32
    hi = np.polyfit(TC[(TC >= 0.55) & (TC <= 0.75)], m[(TC >= 0.55) & (TC <= 0.75)], 1)[0]
    lo = np.polyfit(TC[(TC >= 0.22) & (TC <= 0.32)], m[(TC >= 0.22) & (TC <= 0.32)], 1)[0]; return hi - lo
print(f"bulk pooled energy Tg {TB[0.8][0]:.3f} (T≤0.7: {TB[0.7][0]:.3f}); slope step {step(B.mean(0)):.2f}")
D = {(k, h): load(k, h) for k in ("free", "rough") for h in SEEDS}
P = {}
print("\nregion − bulk, pooled curve [95 % bootstrap over runs and melts] | T≤0.7 version | slope step / bulk step")
for (kind, h), runs in D.items():
    R = ROUGH_R if kind == "rough" else FREE_R; ss = sorted(runs); idx = rng.integers(0, len(ss), (NB, len(ss)))
    for j, r in enumerate(R):
        if runs[ss[0]][1][j] < 400: continue
        C = np.array([runs[s][0][j] for s in ss]); out = {}
        for t in (0.8, 0.7):
            v = hp(C.mean(0), t)[0] - TB[t][0]; bs = hp(C[idx].mean(1), t) - TB[t][1]; out[t] = (v, *np.percentile(bs, [2.5, 97.5]))
        P[(kind, h, r)] = (C, ss, out)
        st = step(C.mean(0)) / step(B.mean(0))
        print(f"   {kind:5s} {h:3s} {r:3s}: {out[0.8][0]:+.3f} [{out[0.8][1]:+.3f}, {out[0.8][2]:+.3f}] | {out[0.7][0]:+.3f} [{out[0.7][1]:+.3f}, {out[0.7][2]:+.3f}] | step {st:.2f}  (beads {runs[ss[0]][1][j]})")
print("\nrough − free at the same depth below the free surface, pooled, paired bootstrap over seeds")
for h in SEEDS:
    for rr, fr in (("F1", "L1"), ("F2", "L2"), ("F3", "L3")):
        if (("rough", h, rr) not in P) or (("free", h, fr) not in P): continue
        Cr, sr, _ = P[("rough", h, rr)]; Cf, sf, _ = P[("free", h, fr)]; com = sorted(set(sr) & set(sf))
        Cr = Cr[[sr.index(s) for s in com]]; Cf = Cf[[sf.index(s) for s in com]]; idx = rng.integers(0, len(com), (NB, len(com)))
        v = hp(Cr.mean(0))[0] - hp(Cf.mean(0))[0]; bs = hp(Cr[idx].mean(1)) - hp(Cf[idx].mean(1))
        print(f"   {h:3s} {rr}−{fr}: {v:+.3f} [{np.percentile(bs, 2.5):+.3f}, {np.percentile(bs, 97.5):+.3f}]")
print("\nfree L2 by thickness (pooled, independent bootstrap): ", end="")
for h in ("h6", "h10"):
    a, b = P[("free", h, "L2")][0], P[("free", "h20", "L2")][0]
    bs = hp(a[rng.integers(0, len(a), (NB, len(a)))].mean(1)) - hp(b[rng.integers(0, len(b), (NB, len(b)))].mean(1))
    print(f"{h} − h20 {hp(a.mean(0))[0] - hp(b.mean(0))[0]:+.3f} [{np.percentile(bs, 2.5):+.3f}, {np.percentile(bs, 97.5):+.3f}]   ", end="")
print()

# ---------------------------------------------------------------- figure: pooled profile (L1/F1 shown as open: no kink)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
COL = {"h20": "#2a6fb0", "h10": "#7a4fa8", "h6": "#c8641e"}; OFF = {"h20": -0.08, "h10": 0.0, "h6": 0.08}
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1, 1, 0.8]})
DEP = {"L1": .5, "L2": 1.5, "L3": 2.5, "F1": .5, "F2": 1.5, "F3": 2.5}
for i, kind in enumerate(("free", "rough")):
    for h in SEEDS:
        regs = [r for r in (["L2", "L3", "int"] if kind == "free" else ["F2", "F3", "int"]) if (kind, h, r) in P]
        x = [DEP.get(r, {"free": {"h20": 4.0, "h10": 3.6}, "rough": {"h20": 4.0, "h10": 4.0}}[kind].get(h)) for r in regs]
        y = [P[(kind, h, r)][2][0.8] for r in regs]
        ax[i].errorbar(np.array(x) + OFF[h], [v[0] for v in y], yerr=[[v[0] - v[1] for v in y], [v[2] - v[0] for v in y]], fmt="o-", color=COL[h], lw=2, ms=6, capsize=3, label=f"{h}")
    ax[i].axhline(0, color="k", lw=0.8); ax[i].axvspan(0, 1, color="0.9"); ax[i].text(0.5, 0.05, "outer 1σ:\nno energy kink\n(step 0.1–0.3 × bulk)", ha="center", fontsize=8)
    ax[i].set_xticks([0.5, 1.5, 2.5, 4.0]); ax[i].set_xticklabels(["0–1", "1–2", "2–3", "interior"]); ax[i].set_xlim(0, 4.6); ax[i].set_ylim(-0.13, 0.09)
    ax[i].set_xlabel("depth below the free surface (bead-count units ≈ σ)"); ax[i].set_ylabel("layer energy Tg − bulk (pooled, 95 %)")
    ax[i].set_title(f"({'ab'[i]}) {kind} films"); ax[i].legend()
for h in SEEDS:
    for k, r in enumerate(("S2", "S1")):
        v = P[("rough", h, r)][2][0.8]; ax[2].errorbar(k + OFF[h] * 2, v[0], yerr=[[v[0] - v[1]], [v[2] - v[0]]], fmt="s", color=COL[h], ms=6, capsize=3, label=h if k == 0 else None)
ax[2].axhline(0, color="k", lw=0.8); ax[2].set_xticks([0, 1]); ax[2].set_xticklabels(["S2 (1–2 from crystal)", "S1 (0–1 from crystal)"]); ax[2].set_xlim(-0.5, 1.5); ax[2].set_ylim(-0.13, 0.09)
ax[2].set_title("(c) rough films: next to the crystal"); ax[2].set_ylabel("layer energy Tg − bulk (pooled, 95 %)"); ax[2].legend()
fig.tight_layout(); fig.savefig("figures/layers_pooled.png", dpi=110)
