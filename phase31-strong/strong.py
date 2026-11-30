"""Phase 31: does stronger adsorption help 5 sigma films? 30 seeds each at eps_ps = 1.3 and 2.0 on the rough substrate,
paired by seed with eps 0.78 (Phase 28, seeds 1-30) and free films (Phase 28, seeds 7-30); bulk = the 16 independent
Phase 29 melts (melt means of 2 velocity seeds).
Observables: thickness (col 2), total PE per polymer bead (col 6), polymer-polymer pair energy per bead (col 7; the
substrate term removed). Tg: hinge T <= 0.8 (grid 0.25-0.75) per run, 4 alternative fit methods; pooled curves.
Graded against the README predictions. Usage: python strong.py
"""
import os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
P17, P28, P29 = "../phase17-thin", "../phase28-energy", "../phase29-bulkmelts"
TC = np.round(np.arange(0.21, 0.80, 0.01), 3)
GRID_B = np.round(np.arange(0.30, 0.7001, 0.001), 3)
NBOOT = 1000
rng = np.random.default_rng(31)
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

# ---------------------------------------------------------------- fits (identical to Phases 28-30)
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
OBS = ("X", "E", "P"); OBN = {"X": "thickness", "E": "energy", "P": "pair E (poly-poly)"}
COL = {"rough": {"X": 2, "E": 6, "P": 7}, "free": {"X": 2, "E": 5, "P": 6}, "bulk": {"X": 2, "E": 5, "P": 6}}
def done(f): return os.path.exists(f) and os.path.exists(f.replace("/cool_", "/glass_").replace(".dat", ".data"))
RUNS = {}                                  # (arm, key) -> array ; arm in e0.78 / e1.3 / e2.0 / free / bulk
for e in ("1.3", "2.0"):
    for s in range(1, 31):
        f = f"data/cool_h6_s{s}_e{e}_r1e-3.dat"
        if done(f): RUNS[(f"e{e}", s)] = np.loadtxt(f, ndmin=2)
for s in range(1, 31): RUNS[("e0.78", s)] = np.loadtxt(f"{P28}/data/cool_h6_s{s}_e0.78_r1e-3.dat", ndmin=2)
for s in range(7, 31): RUNS[("free", s)] = np.loadtxt(f"{P28}/data/cool_h6_s{s}.dat", ndmin=2)
for m in range(1, 17):
    for v in (1, 2): RUNS[("bulk", (m, v))] = np.loadtxt(f"{P29}/data/cool_m{m}_v{v}.dat", ndmin=2)
ARMOF = lambda a: "rough" if a.startswith("e") else a
TG = {(ob, mn, a, k): fn(d[:, 1], d[:, COL[ARMOF(a)][ob]]) for (a, k), d in RUNS.items() for ob in OBS for mn, fn in METHODS.items()}
def keys(a): return sorted(k for (aa, k) in RUNS if aa == a)
def vals(ob, a, mn=BASE, ks=None):
    if a == "bulk": return np.array([(TG[(ob, mn, "bulk", (m, 1))] + TG[(ob, mn, "bulk", (m, 2))]) / 2 for m in range(1, 17)])
    return np.array([TG[(ob, mn, a, k)] for k in (ks or keys(a))])
FILMS = ("free", "e0.78", "e1.3", "e2.0")
say("Phase 31: 5σ films at eps_ps 0.78 / 1.3 / 2.0 (30 seeds) vs free and bulk")
say("runs: " + "  ".join(f"{a} {len(keys(a))}" for a in FILMS) + "  bulk 16 melts × 2")

# reproducibility vs Phase 17
REP = {}
for e in ("1.3", "2.0"):
    for s in range(1, 7):
        o = f"{P17}/data/cool_h6_s{s}_e{e}_r1e-3.dat"
        if (f"e{e}", s) in RUNS and os.path.exists(o):
            d, d0 = RUNS[(f"e{e}", s)], np.loadtxt(o, ndmin=2)
            REP[(e, s)] = d.shape[0] == d0.shape[0] and np.abs(d[:, 1:3] - d0[:, 1:3]).max() == 0
say(f"reproducible vs Phase 17: {sum(REP.values())} / {len(REP)}" + ("" if all(REP.values()) else "  NOT: " + " ".join(f"e{e}/s{s}" for (e, s), ok in REP.items() if not ok)))

# ---------------------------------------------------------------- film - bulk
POOL = {}
def pooled(ob, a):
    if (ob, a) not in POOL:
        if a == "bulk":
            C = np.array([(curve(RUNS[("bulk", (m, 1))], COL["bulk"][ob], ob) + curve(RUNS[("bulk", (m, 2))], COL["bulk"][ob], ob)) / 2 for m in range(1, 17)])
        else:
            C = np.array([curve(RUNS[(a, k)], COL[ARMOF(a)][ob], ob) for k in keys(a)])
        POOL[(ob, a)] = (hinge_pooled(C.mean(0)[None])[0], hinge_pooled(C[rng.integers(0, len(C), (NBOOT, len(C)))].mean(1)))
    return POOL[(ob, a)]
say("\n-- film − bulk: per seed Welch [95 %] (sd) | pooled [95 %] | 5 methods --")
SH, SG = {}, {}
for ob in OBS:
    for a in FILMS:
        w = welch(vals(ob, a), vals(ob, "bulk")); pa, pb = pooled(ob, a), pooled(ob, "bulk"); lo, hi = pci(pa[1] - pb[1])
        mv = [vals(ob, a, mn).mean() - vals(ob, "bulk", mn).mean() for mn in METHODS]
        sg = "all < 0" if max(mv) < 0 else "all > 0" if min(mv) > 0 else "mixed"
        SH[(ob, a)] = (w, (pa[0] - pb[0], lo, hi)); SG[(ob, a)] = (sg, mv)
        say(f"   {OBN[ob]:18s} {a:5s} {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] (sd {vals(ob, a).std(ddof=1):.3f}) | {pa[0]-pb[0]:+.4f} [{lo:+.4f}, {hi:+.4f}] | "
            + " ".join(f"{x:+.3f}" for x in mv) + f" -> {sg}")

# ---------------------------------------------------------------- adsorption-strength effect, paired by seed
say("\n-- stronger adsorption, paired by seed (seeds 1–30): Tg(eps) − Tg(0.78) [95 %] | pooled [95 %] --")
EF = {}
for ob in OBS:
    for e in ("e1.3", "e2.0"):
        ks = [k for k in keys(e) if k in keys("e0.78")]
        d = tci(vals(ob, e, ks=ks) - vals(ob, "e0.78", ks=ks)); EF[(ob, e)] = d
        pa, pb = pooled(ob, e), pooled(ob, "e0.78"); lo, hi = pci(pa[1] - pb[1])
        say(f"   {OBN[ob]:18s} {e:5s} − e0.78 (n {len(ks)}): {d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}]  half-width {(d[2]-d[1])/2:.4f} | pooled {pa[0]-pb[0]:+.4f} [{lo:+.4f}, {hi:+.4f}]")
say("\n-- substrate effect vs free film (paired, seeds 7–30): Tg(eps) − Tg(free) --")
SUBF = {}
for ob in OBS:
    for e in ("e0.78", "e1.3", "e2.0"):
        ks = [k for k in keys(e) if k in keys("free")]
        SUBF[(ob, e)] = tci(vals(ob, e, ks=ks) - vals(ob, "free", ks=ks))
    say(f"   {OBN[ob]:18s} " + "   ".join(f"{e} {SUBF[(ob, e)][0]:+.4f} [{SUBF[(ob, e)][1]:+.4f}, {SUBF[(ob, e)][2]:+.4f}]" for e in ("e0.78", "e1.3", "e2.0")))

# ---------------------------------------------------------------- grading
say("\n== Grading ==")
g1 = len(REP) == 12 and all(REP.values())
say(f"1. reproducible vs Phase 17 (seeds 1–6, eps 1.3 and 2.0): {sum(REP.values())}/{len(REP)} -> {'PASS' if g1 else 'FAIL'}")
d = EF[("E", "e2.0")]
g2 = 0 <= d[0] <= 0.015 and d[2] < 0.02
say(f"2. small gain at most: eps 2.0 − 0.78 by energy {d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}] (centre in [0, +0.015], upper < +0.02) -> {'PASS' if g2 else 'FAIL'}")
c = [vals("E", a).mean() for a in ("e0.78", "e1.3", "e2.0")]
g3 = c[0] <= c[1] <= c[2]
say(f"3. monotone in eps by energy: " + " ≤ ".join(f"{x:.4f}" for x in c) + f" -> {'PASS' if g3 else 'FAIL'}")
w, p = SH[("E", "e2.0")]; wp, pp = SH[("P", "e2.0")]
g4 = w[2] < 0 and p[2] < 0 and SG[("E", "e2.0")][0] == "all < 0" and wp[2] < 0 and pp[2] < 0
say(f"4. eps 2.0 film still below bulk by energy: total {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}] pooled {p[0]:+.4f} [{p[1]:+.4f}, {p[2]:+.4f}] "
    f"({SG[('E', 'e2.0')][0]}); pair E {wp[0]:+.4f} [{wp[1]:+.4f}, {wp[2]:+.4f}] pooled {pp[0]:+.4f} [{pp[1]:+.4f}, {pp[2]:+.4f}] -> {'PASS' if g4 else 'FAIL'}")
dx = EF[("X", "e2.0")]; hw = (dx[2] - dx[1]) / 2
say(f"5. thickness resolution: eps 2.0 − 0.78 by thickness {dx[0]:+.4f} [{dx[1]:+.4f}, {dx[2]:+.4f}], half-width {hw:.4f} (≤ 0.02) -> {'PASS' if hw <= 0.02 else 'FAIL'}")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
EPS = {"e0.78": 0.78, "e1.3": 1.3, "e2.0": 2.0}
cols = {"X": "#2a6fb0", "E": "#c4622d", "P": "#7a5aa6"}
a = ax[0]
for ob in OBS:
    x = [EPS[e] for e in EPS]; y = [SH[(ob, e)][0][0] for e in EPS]
    err = np.array([[SH[(ob, e)][0][0] - SH[(ob, e)][0][1], SH[(ob, e)][0][2] - SH[(ob, e)][0][0]] for e in EPS]).T
    a.errorbar(x, y, yerr=err, fmt="o-", color=cols[ob], capsize=3, label=OBN[ob])
    a.axhline(SH[(ob, "free")][0][0], color=cols[ob], ls=":", lw=1)
a.axhline(0, color="k", lw=0.8); a.set_xlabel("ε_ps (rough substrate)"); a.set_ylabel("film Tg − bulk Tg (5σ, 95 %)")
a.set_title("(a) 5σ films vs adsorption strength\n(dotted: free film, same observable)"); a.legend(fontsize=8)
a = ax[1]
for i, ob in enumerate(OBS):
    for j, e in enumerate(("e1.3", "e2.0")):
        d = EF[(ob, e)]; a.errorbar(j + (i - 1) * 0.12, d[0], yerr=[[d[0] - d[1]], [d[2] - d[0]]], fmt="o", color=cols[ob], capsize=3, label=OBN[ob] if j == 0 else None)
a.axhline(0, color="k", lw=0.8); a.set_xticks([0, 1]); a.set_xticklabels(["ε 1.3 − 0.78", "ε 2.0 − 0.78"]); a.set_ylabel("paired Tg difference (30 seeds, 95 %)")
a.set_title("(b) gain from stronger adsorption"); a.legend(fontsize=8)
a = ax[2]
for k, e in enumerate(("e0.78", "e2.0")):
    y = vals("E", e) - vals("E", "bulk").mean(); a.plot(np.full(len(y), k) + rng.uniform(-0.15, 0.15, len(y)), y, "o", ms=3, color=cols["E"], alpha=0.6)
    y = vals("X", e) - vals("X", "bulk").mean(); a.plot(np.full(len(y), k + 2.5) + rng.uniform(-0.15, 0.15, len(y)), y, "o", ms=3, color=cols["X"], alpha=0.6)
a.axhline(0, color="k", lw=0.8); a.set_xticks([0, 1, 2.5, 3.5]); a.set_xticklabels(["ε 0.78\nenergy", "ε 2.0\nenergy", "ε 0.78\nthickness", "ε 2.0\nthickness"])
a.set_ylabel("per-seed Tg − bulk mean"); a.set_title("(c) per-seed scatter")
fig.tight_layout(); fig.savefig("figures/strong.png", dpi=130)
with open("logs/strong_analysis.out", "w") as f: f.write("\n".join(LOG) + "\n")
