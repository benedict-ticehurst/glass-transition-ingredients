"""Phase 30: are the 5 sigma results stable under a 3.3x slower cooling rate (q = 3e-4 vs 1e-3)?
Same initial states and velocity seeds at both rates:
  films: free and rough eps 0.78 h6, seeds 7-30 (1e-3 runs from Phase 28);
  bulk:  the 16 independent Phase 29 melts, velocity seed 1 (1e-3 runs from Phase 29).
Tg by thickness/volume and by PE per bead: hinge T <= 0.8 (grid 0.25-0.75) per run, 4 alternative fit methods,
pooled curves with bootstrap. Rate changes are paired by seed (films) and by melt (bulk).
Graded against the README predictions. Usage: python rate.py
"""
import os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
P28, P29 = "../phase28-energy", "../phase29-bulkmelts"
TC = np.round(np.arange(0.21, 0.80, 0.01), 3)
GRID_B = np.round(np.arange(0.30, 0.7001, 0.001), 3)
NBOOT = 1000
rng = np.random.default_rng(30)
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

# ---------------------------------------------------------------- fits (identical to Phases 28-29)
def hinge(T, y, lo=0.25, hi=0.75, tmax=0.8, step=0.001):
    m = T <= tmax; T, y = T[m], y[m]; best = (np.inf, None)
    for Tb in np.arange(lo, hi + 1e-9, step):
        x = T - Tb; A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        c = np.linalg.lstsq(A, y, rcond=None)[0]; r = ((A @ c - y) ** 2).sum()
        if r < best[0]: best = (r, Tb)
    return best[1]
def twoline(T, y, g, l):
    a = np.polyfit(T[(T >= g[0]) & (T <= g[1])], y[(T >= g[0]) & (T <= g[1])], 1)
    b = np.polyfit(T[(T >= l[0]) & (T <= l[1])], y[(T >= l[0]) & (T <= l[1])], 1)
    return (b[1] - a[1]) / (a[0] - b[0])
METHODS = {"hinge T≤0.8": lambda T, y: hinge(T, y, 0.25, 0.75, 0.8),
           "hinge T≤0.7": lambda T, y: hinge(T, y, 0.25, 0.65, 0.7),
           "hinge T≤0.9": lambda T, y: hinge(T, y, 0.25, 0.80, 0.9),
           "2-line .22-.36/.58-.78": lambda T, y: twoline(T, y, (0.22, 0.36), (0.58, 0.78)),
           "2-line .22-.32/.65-.85": lambda T, y: twoline(T, y, (0.22, 0.32), (0.65, 0.85))}
BASE = "hinge T≤0.8"
_P = []
for Tb in GRID_B:
    x = TC - Tb; A = np.column_stack([np.ones_like(TC), x, np.maximum(x, 0)]); _P.append(A @ np.linalg.pinv(A))
_P = np.array(_P)
def hinge_pooled(Y):
    R = Y[None, :, :] - np.einsum("bij,nj->bni", _P, Y)
    return GRID_B[np.argmin((R ** 2).sum(-1), axis=0)]
def curve(d, col, ob):
    o = np.argsort(d[:, 1]); y = np.interp(TC, d[o, 1], d[o, col])
    return y / y[-1] if ob == "X" else y - y[-1]
pci = lambda a: np.percentile(a, [2.5, 97.5])
def tci(d):
    d = np.asarray(d); hw = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d)); return d.mean(), d.mean() - hw, d.mean() + hw
def welch(a, b):
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b); se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1)); hw = stats.t.ppf(0.975, df) * se
    m = a.mean() - b.mean(); return m, m - hw, m + hw

# ---------------------------------------------------------------- data
SEEDS, MELTS = range(7, 31), range(1, 17)
COL = {"rough": {"X": 2, "E": 6}, "free": {"X": 2, "E": 5}, "bulk": {"X": 2, "E": 5}}
def fname(arm, r, k):
    if arm == "rough": return (f"{P28}/data/cool_h6_s{k}_e0.78_r1e-3.dat" if r == "1e-3" else f"data/cool_h6_s{k}_e0.78_r3e-4.dat")
    if arm == "free":  return (f"{P28}/data/cool_h6_s{k}.dat" if r == "1e-3" else f"data/cool_h6_s{k}_r3e-4.dat")
    return f"{P29}/data/cool_m{k}_v1.dat" if r == "1e-3" else f"data/cool_m{k}_v1_r3e-4.dat"
def done(f): return os.path.exists(f) and os.path.exists(f.replace("/cool_", "/glass_").replace(".dat", ".data"))
RAW = {}
for arm, ks in (("rough", SEEDS), ("free", SEEDS), ("bulk", MELTS)):
    for k in ks:
        if all(done(fname(arm, r, k)) for r in ("1e-3", "3e-4")):
            for r in ("1e-3", "3e-4"): RAW[(arm, r, k)] = np.loadtxt(fname(arm, r, k), ndmin=2)
K = {arm: [k for k in ks if (arm, "3e-4", k) in RAW] for arm, ks in (("rough", SEEDS), ("free", SEEDS), ("bulk", MELTS))}
PAIR = [s for s in SEEDS if s in K["rough"] and s in K["free"]]
TG = {(ob, mn, arm, r, k): fn(d[:, 1], d[:, COL[arm][ob]]) for (arm, r, k), d in RAW.items() for ob in ("X", "E") for mn, fn in METHODS.items()}
def v(ob, arm, r, mn=BASE, ks=None): return np.array([TG[(ob, mn, arm, r, k)] for k in (ks or K[arm])])
OBN = {"X": "thickness", "E": "energy"}
say("Phase 30: 5σ films and bulk at q = 3e-4 vs 1e-3 (same initial states and velocity seeds)")
say(f"runs with both rates: rough {len(K['rough'])}/24, free {len(K['free'])}/24, bulk {len(K['bulk'])}/16")

# ---------------------------------------------------------------- 1. bulk rate effect
say("\n-- bulk Tg, 3e-4 − 1e-3 (paired by melt, velocity seed 1) --")
BR = {}
for ob in ("X", "E"):
    d = v(ob, "bulk", "3e-4") - v(ob, "bulk", "1e-3"); BR[ob] = tci(d)
    say(f"   {OBN[ob]:9s} 1e-3 {v(ob, 'bulk', '1e-3').mean():.4f}  3e-4 {v(ob, 'bulk', '3e-4').mean():.4f}  change {BR[ob][0]:+.4f} [{BR[ob][1]:+.4f}, {BR[ob][2]:+.4f}]"
        f"  (sd per run {v(ob, 'bulk', '1e-3').std(ddof=1):.4f} -> {v(ob, 'bulk', '3e-4').std(ddof=1):.4f})")

# ---------------------------------------------------------------- 2. film - bulk at each rate
POOL = {}
def pooled(ob, arm, r):
    if (ob, arm, r) not in POOL:
        C = np.array([curve(RAW[(arm, r, k)], COL[arm][ob], ob) for k in K[arm]])
        POOL[(ob, arm, r)] = (hinge_pooled(C.mean(0)[None])[0], hinge_pooled(C[rng.integers(0, len(C), (NBOOT, len(C)))].mean(1)))
    return POOL[(ob, arm, r)]
say("\n-- film − bulk at each rate: per seed Welch [95 %] | pooled [95 %] | sign rule (5 methods) --")
SH, SG = {}, {}
for arm in ("free", "rough"):
    for ob in ("X", "E"):
        for r in ("1e-3", "3e-4"):
            w = welch(v(ob, arm, r), v(ob, "bulk", r)); pa, pb = pooled(ob, arm, r), pooled(ob, "bulk", r); lo, hi = pci(pa[1] - pb[1])
            vals = [v(ob, arm, r, mn).mean() - v(ob, "bulk", r, mn).mean() for mn in METHODS]
            sg = "all < 0" if max(vals) < 0 else "all > 0" if min(vals) > 0 else "mixed"
            SH[(ob, arm, r)] = (w, (pa[0] - pb[0], lo, hi)); SG[(ob, arm, r)] = (sg, vals)
            say(f"   {arm:5s} {OBN[ob]:9s} q {r}: {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] | {pa[0]-pb[0]:+.4f} [{lo:+.4f}, {hi:+.4f}] | "
                + " ".join(f"{x:+.3f}" for x in vals) + f" -> {sg}")

# ---------------------------------------------------------------- 3. rate change of film - bulk
say("\n-- rate change of film − bulk: [film(3e-4) − film(1e-3)] − [bulk(3e-4) − bulk(1e-3)], paired within arm --")
DR = {}
for arm in ("free", "rough"):
    for ob in ("X", "E"):
        f = v(ob, arm, "3e-4") - v(ob, arm, "1e-3"); b = v(ob, "bulk", "3e-4") - v(ob, "bulk", "1e-3")
        DR[(ob, arm)] = welch(f, b)
        say(f"   {arm:5s} {OBN[ob]:9s} film change {f.mean():+.4f}  bulk change {b.mean():+.4f}  -> {DR[(ob, arm)][0]:+.4f} [{DR[(ob, arm)][1]:+.4f}, {DR[(ob, arm)][2]:+.4f}]")

# ---------------------------------------------------------------- 4. substrate effect
say("\n-- substrate effect rough − free (paired by seed) at each rate, and its rate change --")
SUB = {}
for ob in ("X", "E"):
    a = {r: v(ob, "rough", r, ks=PAIR) - v(ob, "free", r, ks=PAIR) for r in ("1e-3", "3e-4")}
    SUB[ob] = (tci(a["1e-3"]), tci(a["3e-4"]), tci(a["3e-4"] - a["1e-3"]))
    say(f"   {OBN[ob]:9s} (n {len(PAIR)}) 1e-3 {SUB[ob][0][0]:+.4f} [{SUB[ob][0][1]:+.4f}, {SUB[ob][0][2]:+.4f}]   3e-4 {SUB[ob][1][0]:+.4f} "
        f"[{SUB[ob][1][1]:+.4f}, {SUB[ob][1][2]:+.4f}]   change {SUB[ob][2][0]:+.4f} [{SUB[ob][2][1]:+.4f}, {SUB[ob][2][2]:+.4f}]")

# ---------------------------------------------------------------- grading
say("\n== Grading ==")
g1 = all(BR[ob][2] < 0 and -0.02 <= BR[ob][0] <= -0.003 for ob in ("X", "E"))
say(f"1. bulk Tg falls at slower cooling: volume {BR['X'][0]:+.4f} [{BR['X'][1]:+.4f}, {BR['X'][2]:+.4f}], energy {BR['E'][0]:+.4f} "
    f"[{BR['E'][1]:+.4f}, {BR['E'][2]:+.4f}] (upper < 0, centre in [−0.02, −0.003]) -> {'PASS' if g1 else 'FAIL'}")
g2 = DR[("X", "free")][0] < 0 and DR[("E", "free")][0] < 0 and DR[("E", "free")][2] < 0
say(f"2. free-surface drop grows at slower cooling: Δ(free − bulk) thickness {DR[('X', 'free')][0]:+.4f}, energy {DR[('E', 'free')][0]:+.4f} "
    f"[{DR[('E', 'free')][1]:+.4f}, {DR[('E', 'free')][2]:+.4f}] (both < 0, energy upper < 0) -> {'PASS' if g2 else 'FAIL'}")
g3 = abs(SUB["E"][2][0]) <= 0.01 and SUB["E"][2][1] <= 0 <= SUB["E"][2][2] and abs(SUB["X"][2][0]) <= 0.02
say(f"3. substrate effect rate-stable: change energy {SUB['E'][2][0]:+.4f} [{SUB['E'][2][1]:+.4f}, {SUB['E'][2][2]:+.4f}] (|.| ≤ 0.01, CI ∋ 0), "
    f"thickness {SUB['X'][2][0]:+.4f} (|.| ≤ 0.02) -> {'PASS' if g3 else 'FAIL'}")
w, p = SH[("E", "rough", "3e-4")]
g4 = w[2] < 0 and p[2] < 0 and SG[("E", "rough", "3e-4")][0] == "all < 0"
say(f"4. supported 5σ film below bulk by energy at 3e-4: {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}], pooled {p[0]:+.4f} [{p[1]:+.4f}, {p[2]:+.4f}], "
    f"methods {SG[('E', 'rough', '3e-4')][0]} -> {'PASS' if g4 else 'FAIL'}")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cols = {"free": "#c4622d", "rough": "#2a6fb0"}
for i, ob in enumerate(("X", "E")):
    a = ax[i]
    for arm in ("free", "rough"):
        y = [SH[(ob, arm, r)][0][0] for r in ("1e-3", "3e-4")]
        e = np.array([[SH[(ob, arm, r)][0][0] - SH[(ob, arm, r)][0][1], SH[(ob, arm, r)][0][2] - SH[(ob, arm, r)][0][0]] for r in ("1e-3", "3e-4")]).T
        a.errorbar([0, 1], y, yerr=e, fmt="o-", color=cols[arm], capsize=3, label=f"{arm} 5σ − bulk")
    a.axhline(0, color="k", lw=0.8); a.set_xticks([0, 1]); a.set_xticklabels(["q = 1e-3", "q = 3e-4"]); a.set_xlim(-0.4, 1.4)
    a.set_ylabel(f"film Tg − bulk Tg ({OBN[ob]})"); a.set_title(f"({'ab'[i]}) {OBN[ob]}: bulk change {BR[ob][0]:+.4f}"); a.legend(fontsize=8)
a = ax[2]; labs, vals, los, his = [], [], [], []
for ob in ("X", "E"):
    for arm in ("free", "rough"):
        labs.append(f"Δ({arm} − bulk), {OBN[ob]}"); d = DR[(ob, arm)]; vals.append(d[0]); los.append(d[1]); his.append(d[2])
    labs.append(f"Δ(rough − free), {OBN[ob]}"); d = SUB[ob][2]; vals.append(d[0]); los.append(d[1]); his.append(d[2])
y = np.arange(len(labs))[::-1]
a.errorbar(vals, y, xerr=[np.array(vals) - los, np.array(his) - vals], fmt="o", color="0.25", capsize=3)
a.axvline(0, color="k", lw=0.8); a.set_yticks(y); a.set_yticklabels(labs, fontsize=8); a.set_xlabel("change from q = 1e-3 to 3e-4 (95 %)")
a.set_title("(c) rate changes, paired")
fig.tight_layout(); fig.savefig("figures/rate.png", dpi=130)
with open("logs/rate_analysis.out", "w") as f: f.write("\n".join(LOG) + "\n")
