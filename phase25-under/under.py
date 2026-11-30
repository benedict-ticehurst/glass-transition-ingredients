"""Phase 25: add, don't convert. Film Tg of a 4600-bead mobile film on 2650 frozen beads ("under", 48 seeds)
vs the same mass on the plain rough crystal (h = 6: Phase 21 seeds 1-30 + new seeds 31-48) and fixed-area bulk (18 seeds).
Per-seed hinge Tg (grid 0.25-0.75, T <= 0.8); pooled-curve Tg (h normalised at T = 0.79, seed mean, one hinge on
0.30-0.70; bootstrap over seeds). Welch t for unpaired differences. Graded against README predictions.
Usage: python under.py
"""
import os
import numpy as np
from scipy import stats

os.chdir(os.path.dirname(os.path.abspath(__file__)))
TB_GRID = np.linspace(0.25, 0.75, 501)
GRID_B = np.linspace(0.30, 0.70, 201)
TC = np.round(np.arange(0.21, 0.80, 0.01), 3)
NBOOT = 1000
P21 = "../phase21-thin-stats/"
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)


def hinge(T, y, grid=TB_GRID):
    best = (np.inf, None)
    for Tb in grid:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        c = np.linalg.lstsq(A, y, rcond=None)[0]
        s = np.sum((A @ c - y) ** 2)
        if s < best[0]:
            best = (s, Tb)
    return best[1]


def path(x, s):
    if x == "bulk":
        return f"../phase03-films/data/cool_bulkuni_s{s}.dat" if s <= 6 else f"{P21}data/cool_bulkuni_s{s}.dat"
    if x == "plain":
        if s <= 3: return f"../phase08-rough/data/cool_h6_s{s}_e0.78_r1e-3.dat"
        if s <= 6: return f"../phase17-thin/data/cool_h6_s{s}_e0.78_r1e-3.dat"
        if s <= 30: return f"{P21}data/cool_h6_s{s}_e0.78_r1e-3.dat"
        return f"data/cool_h6_s{s}_e0.78_r1e-3.dat"
    return f"data/cool_h9.5_s{s}_under.dat"


def done(p):
    return os.path.exists(p) and os.path.exists(p.replace("/cool_", "/glass_").replace(".dat", ".data"))


COL = {"bulk": 2, "plain": 2, "under": 2}     # under file: step T h_mob h_all A Ead -> h_mob is column 2
SEEDS = {"bulk": range(1, 19), "plain": range(1, 49), "under": range(1, 49)}
TG, CUR, H79 = {}, {}, {}
for x in SEEDS:
    for s in SEEDS[x]:
        p = path(x, s)
        if not done(p):
            continue
        d = np.loadtxt(p, comments="#", ndmin=2)
        sel = d[:, 1] <= 0.8; o = np.argsort(d[:, 1])
        TG[(x, s)] = hinge(d[sel, 1], d[sel, COL[x]])
        c = np.interp(TC, d[o, 1], d[o, COL[x]])
        CUR[(x, s)] = c / c[-1]; H79[(x, s)] = c[-1]


def S(x, lo=1, hi=99):
    return [s for s in SEEDS[x] if (x, s) in TG and lo <= s <= hi]


def v(x, lo=1, hi=99):
    return np.array([TG[(x, s)] for s in S(x, lo, hi)])


def welch(a, b):
    ma, mb = a.mean(), b.mean(); va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    se = np.sqrt(va + vb); df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    h = stats.t.ppf(0.975, df) * se
    return ma - mb, se, ma - mb - h, ma - mb + h


rng = np.random.default_rng(25)


def pooled(x, boot=NBOOT):
    C = np.array([CUR[(x, s)] for s in S(x)])
    tg = hinge(TC, C.mean(0), GRID_B)
    bs = np.array([hinge(TC, C[rng.integers(0, len(C), len(C))].mean(0), GRID_B) for _ in range(boot)])
    return tg, bs


say("Phase 25: add, don't convert")
say("runs: " + "  ".join(f"{x} {len(S(x))}" for x in SEEDS))
tb, tp, tu = v("bulk"), v("plain"), v("under")
say(f"\nPer-seed Tg: bulk {tb.mean():.4f} ± {tb.std(ddof=1)/np.sqrt(len(tb)):.4f} (sd {tb.std(ddof=1):.4f}, n {len(tb)})")
for x, a in [("plain", tp), ("under", tu)]:
    say(f"             {x:5s} {a.mean():.4f} ± {a.std(ddof=1)/np.sqrt(len(a)):.4f} (sd {a.std(ddof=1):.4f}, n {len(a)})")
du_p = welch(tu, tp); du_b = welch(tu, tb); dp_b = welch(tp, tb)
say(f"\nunder − plain  {du_p[0]:+.4f} ± {du_p[1]:.4f}  95 % [{du_p[2]:+.4f}, {du_p[3]:+.4f}]")
say(f"under − bulk   {du_b[0]:+.4f} ± {du_b[1]:.4f}  95 % [{du_b[2]:+.4f}, {du_b[3]:+.4f}]")
say(f"plain − bulk   {dp_b[0]:+.4f} ± {dp_b[1]:.4f}  95 % [{dp_b[2]:+.4f}, {dp_b[3]:+.4f}]")
PB, PP, PU = pooled("bulk"), pooled("plain"), pooled("under")
pci = lambda a: np.percentile(a, [2.5, 97.5])
say(f"\nPooled curves: bulk {PB[0]:.4f}, plain {PP[0]:.4f}, under {PU[0]:.4f}")
for lab, A, B in [("under − plain", PU, PP), ("under − bulk", PU, PB), ("plain − bulk", PP, PB)]:
    lo, hi = pci(A[1] - B[1]); say(f"  {lab:14s} {A[0]-B[0]:+.4f}  95 % [{lo:+.4f}, {hi:+.4f}]")
h79p = np.array([H79[("plain", s)] for s in S("plain")]); h79u = np.array([H79[("under", s)] for s in S("under")])
say(f"\nh(0.79): plain {h79p.mean():.3f} (sd {h79p.std(ddof=1):.3f}), under mobile {h79u.mean():.3f} (sd {h79u.std(ddof=1):.3f})")
old, new = v("plain", 1, 30), v("plain", 31, 48)
rep = welch(new, old) if len(new) > 1 else (np.nan,) * 4
say(f"plain seeds 31-48 − 1-30: {rep[0]:+.4f} [{rep[2]:+.4f}, {rep[3]:+.4f}] (n {len(new)} vs {len(old)})")
sr = tu.std(ddof=1) / tp.std(ddof=1)
F = sr ** 2; dfu, dfp = len(tu) - 1, len(tp) - 1
srlo, srhi = np.sqrt(F / stats.f.ppf(0.975, dfu, dfp)), np.sqrt(F / stats.f.ppf(0.025, dfu, dfp))
say(f"sd ratio under/plain {sr:.2f}  95 % [{srlo:.2f}, {srhi:.2f}]")

say("\n== Grading ==")
g1 = abs(h79u.mean() / h79p.mean() - 1) < 0.03
say(f"1. h(0.79) under/plain = {h79u.mean()/h79p.mean():.3f} (within 3 %) -> {'PASS' if g1 else 'FAIL'}")
g2 = du_p[2] > 0 and 0.008 <= du_p[0] <= 0.028
say(f"2. under − plain {du_p[0]:+.4f} [{du_p[2]:+.4f}, {du_p[3]:+.4f}] (> 0, centre in [+0.008, +0.028]) -> {'PASS' if g2 else 'FAIL'}")
plo = pci(PU[1] - PB[1])[0]
g3 = du_b[2] > 0 and plo > 0
say(f"3. under − bulk lower bounds: per-seed {du_b[2]:+.4f}, pooled {plo:+.4f} (both > 0) -> {'PASS' if g3 else 'FAIL'}")
g4 = abs(rep[0]) < 0.02
say(f"4. plain new − old {rep[0]:+.4f} (|.| < 0.02) -> {'PASS' if g4 else 'FAIL'}")
g5 = sr < 0.8
say(f"5. sd ratio {sr:.2f} (< 0.8) -> {'PASS' if g5 else 'FAIL'}")

# frozen-layer bookkeeping from the logs
import glob, re
ds = []
for f in glob.glob("logs/log.under_h9.5_s*"):
    m = re.search(r"PHASE25: \S+: frozen (\d+) beads \(z < ([\d.]+)\), mobile (\d+)", open(f).read())
    if m: ds.append((int(m.group(1)), float(m.group(2)), int(m.group(3))))
if ds:
    ds = np.array(ds); say(f"\nfrozen layer: {ds[:,0].mean():.0f} beads (min {ds[:,0].min():.0f}, max {ds[:,0].max():.0f}), "
                           f"d = {ds[:,1].mean():.2f} (sd {ds[:,1].std():.2f}), mobile {ds[:,2].mean():.0f}")

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, C1, C2 = "#333333", "#2171b5", "#d9822b"
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw=dict(width_ratios=[1, 1.3]))
TBm = tb.mean()
groups = [("plain\nseeds 1–30", v("plain", 1, 30), "0.55"), ("plain\nseeds 31–48", v("plain", 31, 48), "0.55"),
          ("plain\nall 48", tp, INK), ("frozen layer\nunder (48)", tu, C1)]
for i, (lab, a, c) in enumerate(groups):
    if len(a) < 2: continue
    jit = (rng.random(len(a)) - 0.5) * 0.25
    ax[0].scatter(i + jit, a - TBm, s=9, color=c, alpha=0.45, lw=0)
    m, se = a.mean() - TBm, a.std(ddof=1) / np.sqrt(len(a)); h = stats.t.ppf(0.975, len(a) - 1) * se
    ax[0].errorbar(i + 0.32, m, yerr=h, fmt="o", color=c, capsize=4, lw=2)
ax[0].axhline(0, color=INK, lw=1); ax[0].axhline(0.018 + (tp.mean() - TBm), color=C1, lw=1, ls=":")
ax[0].set_xticks(range(4), [g[0] for g in groups], fontsize=8)
ax[0].set_ylabel("film Tg − bulk Tg (mobile mass = h6 film)")
ax[0].set_title("(a) per seed, mean ± 95 % (dotted: Phase 24 model)")
for x, c, lab in [("bulk", INK, "bulk"), ("plain", "0.5", "plain crystal"), ("under", C1, "on frozen layer")]:
    C = np.array([CUR[(x, s)] for s in S(x)]).mean(0)
    ax[1].plot(TC, C, "--" if x == "bulk" else "-", color=c, lw=2, label=f"{lab} (pooled Tg {pooled(x, 0)[0]:.3f})")
ax[1].set_xlabel("T"); ax[1].set_ylabel("thickness / thickness at 0.79 (seed mean)")
ax[1].set_title("(b) pooled cooling curves"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/under.png", dpi=130)
with open("under_summary.csv", "w") as f:
    f.write("comparison,method,diff,se,lo95,hi95\n")
    for lab, d in [("under-plain", du_p), ("under-bulk", du_b), ("plain-bulk", dp_b), ("plain31_48-plain1_30", rep)]:
        f.write(f"{lab},per_seed_welch,{d[0]:.4f},{d[1]:.4f},{d[2]:.4f},{d[3]:.4f}\n")
    for lab, A, B in [("under-plain", PU, PP), ("under-bulk", PU, PB), ("plain-bulk", PP, PB)]:
        lo, hi = pci(A[1] - B[1]); f.write(f"{lab},pooled,{A[0]-B[0]:.4f},,{lo:.4f},{hi:.4f}\n")
open("logs/under_analysis.out", "w").write("\n".join(LOG) + "\n")
