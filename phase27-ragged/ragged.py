"""Phase 27: why are the 3.8 sigma plain films ragged? Reruns of Phase 26 (plain h4, under m3050; 48 seeds each) and the
18 fixed-area bulk seeds, with snapshots every 0.02 in T and PE per bead.
  - reproducibility vs the original cooling files;
  - morphology per snapshot: empty 2.5x2.5 sigma^2 columns, bead-count cv over 5x5 cells;
  - energy Tg (hinge of PE per bead vs T), per seed and pooled; thickness/volume Tg as in Phases 25-26.
Graded against README predictions. Usage: python ragged.py
"""
import os, gzip
import numpy as np
from scipy import stats

os.chdir(os.path.dirname(os.path.abspath(__file__)))
TB_GRID = np.linspace(0.25, 0.75, 501); GRID_B = np.linspace(0.30, 0.70, 201)
TC = np.round(np.arange(0.21, 0.80, 0.01), 3); NBOOT = 1000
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

ARMS = {"plain": range(1, 49), "under": range(1, 49), "bulk": range(1, 19)}
def name(x, s):
    return {"plain": f"h4_s{s}_e0.78_r1e-3", "under": f"h9.5_s{s}_m3050", "bulk": f"bulkuni_s{s}"}[x]
def orig(x, s):
    if x == "bulk": return f"../phase03-films/data/cool_bulkuni_s{s}.dat" if s <= 6 else f"../phase21-thin-stats/data/cool_bulkuni_s{s}.dat"
    return f"../phase26-thinner/data/cool_{name(x, s)}.dat"
COLX = {"plain": 2, "under": 2, "bulk": 2}       # thickness / Lz
COLE = {"plain": 6, "under": 6, "bulk": 5}       # PE per bead

def frames(f):
    """yield (timestep, xy array) from a LAMMPS custom dump (id type x y z)"""
    with gzip.open(f, "rt") as g:
        while True:
            l = g.readline()
            if not l: return
            ts = int(g.readline()); g.readline(); n = int(g.readline()); g.readline()
            xlo, xhi = map(float, g.readline().split()[:2]); ylo, yhi = map(float, g.readline().split()[:2]); g.readline()
            g.readline()
            a = np.loadtxt([g.readline() for _ in range(n)], ndmin=2)
            yield ts, np.column_stack([(a[:, 2] - xlo) % (xhi - xlo), (a[:, 3] - ylo) % (yhi - ylo)]), xhi - xlo

def morph(x, s, cool):
    cache = f"data/morph_{name(x, s)}.npy"
    if os.path.exists(cache): return np.load(cache)
    o = np.argsort(cool[:, 0]); out = []
    for ts, xy, Lb in frames(f"dumps/snap_{name(x, s)}.gz"):
        T = np.interp(ts, cool[o, 0], cool[o, 1]) if ts >= cool[o, 0][0] else 1.0
        n12 = np.histogram2d(xy[:, 0], xy[:, 1], bins=12, range=[[0, Lb], [0, Lb]])[0]
        n6 = np.histogram2d(xy[:, 0], xy[:, 1], bins=6, range=[[0, Lb], [0, Lb]])[0]
        out.append((ts, T, (n12 == 0).sum(), n6.std() / n6.mean()))
    out = np.array(out); np.save(cache, out); return out

def glass_guard(x, s):
    """Phase 26 continuity guard on the glass: any 5x5 cell < 25 % of the mean -> excluded"""
    f = f"data/glass_{name(x, s)}.data"
    L = open(f).read().split("\n"); i = next(k for k, l in enumerate(L) if l.startswith("Atoms"))
    rows = []
    for l in L[i + 2:]:
        if not l.strip(): break
        rows.append(l.split()[:6])
    a = np.array(rows, float); p = a[a[:, 2] == 1]
    C = np.histogram2d(p[:, 3] % 30, p[:, 4] % 30, bins=6, range=[[0, 30], [0, 30]])[0]
    return (C < 0.25 * C.mean()).sum() == 0

TX, TE, CX, CE, M, OK, REP = {}, {}, {}, {}, {}, {}, []
for x in ARMS:
    for s in ARMS[x]:
        f = f"data/cool_{name(x, s)}.dat"
        if not (os.path.exists(f) and os.path.exists(f"data/glass_{name(x, s)}.data")): continue
        d = np.loadtxt(f, ndmin=2); d0 = np.loadtxt(orig(x, s), ndmin=2)
        REP.append(d.shape[0] == d0.shape[0] and np.abs(d[:, 1:3] - d0[:, 1:3]).max() == 0)
        sel = d[:, 1] <= 0.8; o = np.argsort(d[:, 1])
        TX[(x, s)] = hinge(d[sel, 1], d[sel, COLX[x]]); TE[(x, s)] = hinge(d[sel, 1], d[sel, COLE[x]])
        cx = np.interp(TC, d[o, 1], d[o, COLX[x]]); CX[(x, s)] = cx / cx[-1]
        ce = np.interp(TC, d[o, 1], d[o, COLE[x]]); CE[(x, s)] = ce - ce[-1]
        OK[(x, s)] = True if x == "bulk" else glass_guard(x, s)
        if x != "bulk": M[(x, s)] = morph(x, s, d)

S = lambda x, ok=True: [s for s in ARMS[x] if (x, s) in TX and (OK[(x, s)] or not ok)]
V = lambda D, x: np.array([D[(x, s)] for s in S(x)])
def welch(a, b):
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b); se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1)); h = stats.t.ppf(0.975, df) * se
    m = a.mean() - b.mean(); return m, se, m - h, m + h
rng = np.random.default_rng(27)
def pooled(C, x, boot=NBOOT):
    A = np.array([C[(x, s)] for s in S(x)]); tg = hinge(TC, A.mean(0), GRID_B)
    return tg, np.array([hinge(TC, A[rng.integers(0, len(A), len(A))].mean(0), GRID_B) for _ in range(boot)])
pci = lambda a: np.percentile(a, [2.5, 97.5])
ms = lambda a: f"{a.mean():.4f} ± {a.std(ddof=1)/np.sqrt(len(a)):.4f} (sd {a.std(ddof=1):.4f}, n {len(a)})"

say("Phase 27: why are the thin plain films ragged?")
say("runs: " + "  ".join(f"{x} {len(S(x, False))} ({len(S(x))} continuous)" for x in ARMS))
say(f"reproducible (T and h/Lz identical to the originals): {sum(REP)} / {len(REP)}")

say("\n-- morphology (snapshots with T >= 0.45) --")
hi = [s for s in S("plain") if TX[("plain", s)] > 0.55]; lo = [s for s in S("plain") if s not in hi]
hole = lambda x, s: (M[(x, s)][M[(x, s)][:, 1] >= 0.45, 2] > 0).any()
cvmax = lambda x, s: M[(x, s)][M[(x, s)][:, 1] >= 0.45, 3].max()
fh = lambda x, ss: (sum(hole(x, s) for s in ss), len(ss))
for lab, x, ss in [("plain, thickness hinge > 0.55", "plain", hi), ("plain, other continuous", "plain", lo),
                   ("plain, dewetted (excluded)", "plain", [s for s in S("plain", False) if not OK[("plain", s)]]),
                   ("under", "under", S("under"))]:
    if not ss: continue
    n, N = fh(x, ss)
    say(f"  {lab:32s}: transient hole in {n} / {N};  max cv (T >= 0.45) median {np.median([cvmax(x, s) for s in ss]):.3f}")
say(f"  high-hinge plain seeds: {hi}")
for s in hi:
    m = M[("plain", s)]; say(f"    s{s}: Tg_h {TX[('plain', s)]:.3f}, Tg_E {TE[('plain', s)]:.3f}, empty columns by T: " +
                             " ".join(f"{T:.2f}:{int(e)}" for _, T, e, _ in m[::3] if T >= 0.4))
# first T at which an excluded film's glass-level hole is already present
dw = [s for s in S("plain", False) if not OK[("plain", s)]]
if dw:
    say("  dewetted seeds, highest T with >= 1 empty column (snapshots): " + ", ".join(
        f"s{s} {M[('plain', s)][M[('plain', s)][:, 2] > 0, 1].max():.2f}" if (M[('plain', s)][:, 2] > 0).any() else f"s{s} none" for s in dw))
    say("  ... and the T = 1 relax: empty columns in the first snapshot of the cooling (T ~ 1): " +
        ", ".join(f"s{s} {int(M[('plain', s)][0, 2])}" for s in dw))

say("\n-- Tg --")
for x in ARMS:
    say(f"  {x:5s} thickness/volume Tg {ms(V(TX, x))}")
    say(f"  {x:5s} energy Tg           {ms(V(TE, x))}")
tb_x, tb_e = V(TX, "bulk"), V(TE, "bulk")
r = stats.spearmanr(V(TX, "plain"), V(TE, "plain"))
say(f"  plain: Spearman(thickness Tg, energy Tg) {r[0]:+.2f} (p {r[1]:.3f}); energy Tg > 0.55 in {(V(TE, 'plain') > 0.55).sum()} / {len(S('plain'))}")
bb = welch(tb_e, tb_x); bp = tb_e - tb_x
say(f"  bulk energy − volume Tg: {bp.mean():+.4f} ± {bp.std(ddof=1)/np.sqrt(len(bp)):.4f} (paired, n {len(bp)})")
P = {(k, x): pooled(C, x) for k, C in (("E", CE), ("X", CX)) for x in ARMS}
say("  pooled:  " + "  ".join(f"{x} X {P[('X', x)][0]:.3f} E {P[('E', x)][0]:.3f}" for x in ARMS))
res = {}
for k, D in (("X", TX), ("E", TE)):
    for lab, a, b in [("plain − bulk", "plain", "bulk"), ("under − bulk", "under", "bulk"), ("under − plain", "under", "plain")]:
        w = welch(V(D, a), V(D, b)); pl, ph = pci(P[(k, a)][1] - P[(k, b)][1]); res[(k, lab)] = (w, P[(k, a)][0] - P[(k, b)][0], pl, ph)
        say(f"  {'energy' if k == 'E' else 'thickness':9s} {lab:14s} per seed {w[0]:+.4f} [{w[2]:+.4f}, {w[3]:+.4f}]   pooled {P[(k, a)][0]-P[(k, b)][0]:+.4f} [{pl:+.4f}, {ph:+.4f}]")

say("\n== Grading ==")
g = sum(REP) == len(REP) == 114
say(f"1. reproducible {sum(REP)} / {len(REP)} (all 114) -> {'PASS' if g else 'FAIL'}")
nh, Nh = fh("plain", hi); nl, Nl = fh("plain", lo); nu, Nu = fh("under", S("under"))
g = nh >= 4 and nl <= 0.25 * Nl and nu <= 0.05 * Nu
say(f"2. holes: high-hinge {nh}/{Nh} (>= 4), other plain {nl}/{Nl} (<= 25 %), under {nu}/{Nu} (<= 5 %) -> {'PASS' if g else 'FAIL'}")
e = V(TE, "plain"); g = e.std(ddof=1) <= 0.052 and (e > 0.55).sum() <= 2
say(f"3. plain energy Tg sd {e.std(ddof=1):.4f} (<= 0.052), > 0.55: {(e > 0.55).sum()} (<= 2) -> {'PASS' if g else 'FAIL'}")
say(f"4. bulk energy − volume {bp.mean():+.4f} (|.| <= 0.01) -> {'PASS' if abs(bp.mean()) <= 0.01 else 'FAIL'}")
a, b, c = res[("E", "plain − bulk")][0][0], res[("E", "under − plain")][0][0], res[("E", "under − bulk")][0][0]
g = abs(a) <= 0.015 and -0.02 <= b <= 0.01 and c < 0
say(f"5. energy: plain − bulk {a:+.4f} (|.| <= 0.015), under − plain {b:+.4f} (in [−0.02, +0.01]), under − bulk {c:+.4f} (< 0) -> {'PASS' if g else 'FAIL'}")

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, C1, C2 = "#333333", "#2171b5", "#d9822b"
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
groups = [("plain\nthickness", V(TX, "plain") - tb_x.mean(), "0.55"), ("plain\nenergy", V(TE, "plain") - tb_e.mean(), INK),
          ("frozen layer\nthickness", V(TX, "under") - tb_x.mean(), "#9ecae1"), ("frozen layer\nenergy", V(TE, "under") - tb_e.mean(), C1)]
for i, (lab, a, c) in enumerate(groups):
    ax[0].scatter(i + (rng.random(len(a)) - 0.5) * 0.25, a, s=9, color=c, alpha=0.5, lw=0)
    h = stats.t.ppf(0.975, len(a) - 1) * a.std(ddof=1) / np.sqrt(len(a))
    ax[0].errorbar(i + 0.32, a.mean(), yerr=h, fmt="o", color=c, capsize=4, lw=2)
ax[0].axhline(0, color=INK, lw=1); ax[0].set_xticks(range(4), [g[0] for g in groups], fontsize=8)
ax[0].set_ylabel("film Tg − bulk Tg (same observable)"); ax[0].set_title("(a) 3.8σ films: thickness vs energy Tg")
for x, c, lab in [("plain", C2, "plain crystal 3.8σ"), ("under", C1, "frozen layer 3.8σ")]:
    ax[1].scatter(V(TE, x), V(TX, x), s=14, color=c, alpha=0.7, lw=0, label=lab)
ax[1].scatter(tb_e, tb_x, s=14, color=INK, marker="s", label="bulk")
ax[1].set_xlabel("energy Tg (per seed)"); ax[1].set_ylabel("thickness / volume Tg (per seed)")
ax[1].set_title("(b) same runs, two observables (no film had a transient hole)"); ax[1].legend(fontsize=8)
for x, c, lab in [("bulk", INK, "bulk"), ("plain", C2, "plain 3.8σ"), ("under", C1, "frozen layer 3.8σ")]:
    A = np.array([CE[(x, s)] for s in S(x)]).mean(0)
    ax[2].plot(TC, A, "--" if x == "bulk" else "-", color=c, lw=2, label=f"{lab} (pooled energy Tg {P[('E', x)][0]:.3f})")
ax[2].set_xlabel("T"); ax[2].set_ylabel("PE per bead − PE(0.79) (seed mean)")
ax[2].set_title("(c) pooled energy curves"); ax[2].legend(fontsize=8)
fig.tight_layout(); fig.savefig("figures/ragged.png", dpi=130)
with open("ragged_summary.csv", "w") as f:
    f.write("observable,comparison,per_seed,lo95,hi95,pooled,plo95,phi95\n")
    for (k, lab), (w, pm, pl, ph) in res.items():
        f.write(f"{'energy' if k == 'E' else 'thickness'},{lab},{w[0]:.4f},{w[2]:.4f},{w[3]:.4f},{pm:.4f},{pl:.4f},{ph:.4f}\n")
open("logs/ragged_analysis.out", "w").write("\n".join(LOG) + "\n")
