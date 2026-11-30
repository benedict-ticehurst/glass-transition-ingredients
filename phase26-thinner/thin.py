"""Phase 26: a thinner film on the frozen layer. 3050 mobile beads on 4200 frozen ("under", Phase 25 h9.5 films)
vs 3050 beads on the plain rough crystal (h = 4), 48 seeds each; bulk = Phase 21's 18 fixed-area seeds.
Same Tg methods as Phase 25 (per-seed hinge, pooled-curve hinge + bootstrap, Welch). Continuity guard: a film whose glass
has an empty 5x5 sigma^2 cell (< 25 % of the mean bead count) is excluded. P4 joins Phase 25's 5 sigma pair.
Usage: python thin.py
"""
import os, glob, re
import numpy as np
from scipy import stats

os.chdir(os.path.dirname(os.path.abspath(__file__)))
TB_GRID = np.linspace(0.25, 0.75, 501); GRID_B = np.linspace(0.30, 0.70, 201)
TC = np.round(np.arange(0.21, 0.80, 0.01), 3); NBOOT = 1000
P21, P25 = "../phase21-thin-stats/", "../phase25-under/"
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

def hinge(T, y, grid=TB_GRID):
    best = (np.inf, None)
    for Tb in grid:
        x = T - Tb; A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        c = np.linalg.lstsq(A, y, rcond=None)[0]; s = np.sum((A @ c - y) ** 2)
        if s < best[0]: best = (s, Tb)
    return best[1]

def path(x, s):
    if x == "bulk": return f"../phase03-films/data/cool_bulkuni_s{s}.dat" if s <= 6 else f"{P21}data/cool_bulkuni_s{s}.dat"
    if x == "plain": return f"data/cool_h4_s{s}_e0.78_r1e-3.dat"
    if x == "under": return f"data/cool_h9.5_s{s}_m3050.dat"
    if x == "plain6":
        if s <= 3: return f"../phase08-rough/data/cool_h6_s{s}_e0.78_r1e-3.dat"
        if s <= 6: return f"../phase17-thin/data/cool_h6_s{s}_e0.78_r1e-3.dat"
        if s <= 30: return f"{P21}data/cool_h6_s{s}_e0.78_r1e-3.dat"
        return f"{P25}data/cool_h6_s{s}_e0.78_r1e-3.dat"
    if x == "under6": return f"{P25}data/cool_h9.5_s{s}_under.dat"

glass = lambda p: p.replace("/cool_", "/glass_").replace(".dat", ".data")

def coverage(f, typ):
    L = open(f).read().split("\n"); i = next(k for k, l in enumerate(L) if l.startswith("Atoms"))
    rows = []
    for l in L[i + 2:]:
        if not l.strip(): break
        rows.append(l.split()[:6])
    a = np.array(rows, float); p = a[a[:, 2] == typ]
    C = np.histogram2d(p[:, 3] % 30, p[:, 4] % 30, bins=6, range=[[0, 30], [0, 30]])[0]
    return int((C < 0.25 * C.mean()).sum()), C.std() / C.mean()

SEEDS = {"bulk": range(1, 19), "plain": range(1, 49), "under": range(1, 49), "plain6": range(1, 49), "under6": range(1, 49)}
TG, CUR, H79, BAD, CV = {}, {}, {}, [], {}
for x in SEEDS:
    for s in SEEDS[x]:
        p = path(x, s)
        if not (os.path.exists(p) and os.path.exists(glass(p))): continue
        if x in ("plain", "under"):
            ne, cv = coverage(glass(p), 1); CV[(x, s)] = cv      # type 1 = mobile polymer in both arms
            if ne > 0: BAD.append((x, s, ne, cv)); continue
        d = np.loadtxt(p, comments="#", ndmin=2)
        sel = d[:, 1] <= 0.8; o = np.argsort(d[:, 1])
        TG[(x, s)] = hinge(d[sel, 1], d[sel, 2])
        c = np.interp(TC, d[o, 1], d[o, 2]); CUR[(x, s)] = c / c[-1]; H79[(x, s)] = c[-1]

S = lambda x: [s for s in SEEDS[x] if (x, s) in TG]
v = lambda x: np.array([TG[(x, s)] for s in S(x)])
def welch(a, b):
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b); se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1)); h = stats.t.ppf(0.975, df) * se
    m = a.mean() - b.mean(); return m, se, m - h, m + h
rng = np.random.default_rng(26)
def pooled(x, boot=NBOOT):
    C = np.array([CUR[(x, s)] for s in S(x)]); tg = hinge(TC, C.mean(0), GRID_B)
    return tg, np.array([hinge(TC, C[rng.integers(0, len(C), len(C))].mean(0), GRID_B) for _ in range(boot)])
pci = lambda a: np.percentile(a, [2.5, 97.5])

say("Phase 26: a thinner film on the frozen layer")
say("runs: " + "  ".join(f"{x} {len(S(x))}" for x in SEEDS))
say(f"continuity guard: {len(BAD)} excluded " + " ".join(f"{x}{s}(empty {n}, cv {c:.2f})" for x, s, n, c in BAD))
for x in ("plain", "under"):
    c = [CV[k] for k in CV if k[0] == x]; say(f"  {x}: bead-count cv mean {np.mean(c):.3f}, max {np.max(c):.3f}")
tb, tp, tu = v("bulk"), v("plain"), v("under")
for x, a in [("bulk", tb), ("plain h4", tp), ("under m3050", tu)]:
    say(f"{x:12s} {a.mean():.4f} ± {a.std(ddof=1)/np.sqrt(len(a)):.4f} (sd {a.std(ddof=1):.4f}, n {len(a)})")
du_p, du_b, dp_b = welch(tu, tp), welch(tu, tb), welch(tp, tb)
for lab, d in [("under − plain", du_p), ("under − bulk", du_b), ("plain − bulk", dp_b)]:
    say(f"{lab:14s} {d[0]:+.4f} ± {d[1]:.4f}  95 % [{d[2]:+.4f}, {d[3]:+.4f}]")
PB, PP, PU = pooled("bulk"), pooled("plain"), pooled("under")
say(f"Pooled: bulk {PB[0]:.4f}, plain {PP[0]:.4f}, under {PU[0]:.4f}")
for lab, A, B in [("under − plain", PU, PP), ("under − bulk", PU, PB), ("plain − bulk", PP, PB)]:
    lo, hi = pci(A[1] - B[1]); say(f"  {lab:14s} {A[0]-B[0]:+.4f}  95 % [{lo:+.4f}, {hi:+.4f}]")
h79p = np.array([H79[("plain", s)] for s in S("plain")]); h79u = np.array([H79[("under", s)] for s in S("under")])
say(f"h(0.79): plain {h79p.mean():.3f} (sd {h79p.std(ddof=1):.3f}), under mobile {h79u.mean():.3f} (sd {h79u.std(ddof=1):.3f})")
d6 = welch(v("under6"), v("plain6"))
say(f"Phase 25 pair (5σ): under − plain {d6[0]:+.4f} ± {d6[1]:.4f} (n {len(S('under6'))} vs {len(S('plain6'))})")
w = np.array([1 / d6[1] ** 2, 1 / du_p[1] ** 2]); m = (w * np.array([d6[0], du_p[0]])).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
say(f"joint (inverse-variance) under − plain {m:+.4f} ± {se:.4f}  95 % [{m-1.96*se:+.4f}, {m+1.96*se:+.4f}]")
dd = (du_p[0] - d6[0], np.hypot(du_p[1], d6[1]))
say(f"thin − thick gain difference {dd[0]:+.4f} ± {dd[1]:.4f} (model +0.004)")
chi = ((d6[0] - 0.018) / d6[1]) ** 2 + ((du_p[0] - 0.022) / du_p[1]) ** 2
say(f"model (+0.018, +0.022) chi² {chi:.2f} on 2 dof, p = {stats.chi2.sf(chi, 2):.3f}")

say("\n== Grading ==")
g1 = abs(h79u.mean() / h79p.mean() - 1) < 0.03 and len(BAD) <= 2
say(f"1. h(0.79) under/plain {h79u.mean()/h79p.mean():.3f}, excluded {len(BAD)} -> {'PASS' if g1 else 'FAIL'}")
say(f"2. plain − bulk {dp_b[0]:+.4f} (< 0) -> {'PASS' if dp_b[0] < 0 else 'FAIL'}")
say(f"3. under − plain {du_p[0]:+.4f} (< +0.015) -> {'PASS' if du_p[0] < 0.015 else 'FAIL'}")
say(f"4. joint upper bound {m+1.96*se:+.4f} (< +0.020) -> {'PASS' if m + 1.96 * se < 0.020 else 'FAIL'}")
plo = pci(PU[1] - PB[1])[0]; above = du_b[2] > 0 and plo > 0
say(f"5. under − bulk lower bounds per-seed {du_b[2]:+.4f}, pooled {plo:+.4f}; above-bulk rule met: {above} -> {'PASS' if not above else 'FAIL'}")
ds = []
for f in glob.glob("logs/log.under_h9.5_s*_m3050"):
    r = re.search(r"PHASE26: \S+: frozen (\d+) beads \(z < ([\d.]+)\), mobile (\d+)", open(f).read())
    if r: ds.append([float(g) for g in r.groups()])
if ds:
    ds = np.array(ds); say(f"\nfrozen layer: {ds[:,0].mean():.0f} beads (min {ds[:,0].min():.0f}, max {ds[:,0].max():.0f}), d = {ds[:,1].mean():.2f} (sd {ds[:,1].std():.2f}), mobile {ds[:,2].mean():.0f}")

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, C1 = "#333333", "#2171b5"
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw=dict(width_ratios=[1, 1.3]))
TBm = tb.mean()
groups = [("plain 5σ\n(Ph. 25)", v("plain6"), "0.55"), ("frozen layer 5σ\n(Ph. 25)", v("under6"), "#9ecae1"),
          ("plain 3.8σ", tp, INK), ("frozen layer 3.8σ", tu, C1)]
for i, (lab, a, c) in enumerate(groups):
    if len(a) < 2: continue
    ax[0].scatter(i + (rng.random(len(a)) - 0.5) * 0.25, a - TBm, s=9, color=c, alpha=0.5, lw=0)
    mm, h = a.mean() - TBm, stats.t.ppf(0.975, len(a) - 1) * a.std(ddof=1) / np.sqrt(len(a))
    ax[0].errorbar(i + 0.32, mm, yerr=h, fmt="o", color=c, capsize=4, lw=2)
ax[0].axhline(0, color=INK, lw=1)
ax[0].set_xticks(range(4), [g[0] for g in groups], fontsize=8); ax[0].set_ylabel("film Tg − bulk Tg")
ax[0].set_title("(a) per seed, mean ± 95 %")
for x, c, ls, lab in [("bulk", INK, "--", "bulk"), ("plain", "0.5", "-", "plain crystal 3.8σ"), ("under", C1, "-", "on frozen layer 3.8σ")]:
    C = np.array([CUR[(x, s)] for s in S(x)]).mean(0)
    ax[1].plot(TC, C, ls, color=c, lw=2, label=f"{lab} (pooled Tg {pooled(x, 0)[0]:.3f})")
ax[1].set_xlabel("T"); ax[1].set_ylabel("thickness / thickness at 0.79 (seed mean)")
ax[1].set_title("(b) pooled cooling curves"); ax[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/thin.png", dpi=130)
with open("thin_summary.csv", "w") as f:
    f.write("comparison,method,diff,se,lo95,hi95\n")
    for lab, d in [("under-plain", du_p), ("under-bulk", du_b), ("plain-bulk", dp_b), ("P25 under-plain", d6)]:
        f.write(f"{lab},per_seed_welch,{d[0]:.4f},{d[1]:.4f},{d[2]:.4f},{d[3]:.4f}\n")
    f.write(f"joint under-plain,inverse_variance,{m:.4f},{se:.4f},{m-1.96*se:.4f},{m+1.96*se:.4f}\n")
open("logs/thin_analysis.out", "w").write("\n".join(LOG) + "\n")
