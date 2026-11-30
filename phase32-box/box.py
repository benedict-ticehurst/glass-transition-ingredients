"""Phase 32: lateral box size. 60 x 60 sigma^2 films (h6 rough eps 0.78 + free, seeds 1-8; h4 rough, seeds 1-12)
vs the 30 x 30 films of Phase 28 (h6 rough seeds 1-48, free 7-30) and Phase 27 (h4 rough, seeds 1-48); bulk = Phase 29.
- continuity guard (Phase 26 rule, cells scaled to the box): a glass with any 5x5 sigma^2 cell < 25 % of the mean
  bead count is dewetted and excluded;
- Tg by thickness (col 2) and PE per bead: hinge T <= 0.8 (grid 0.25-0.75) + 4 alternative methods; pooled curves;
- Tg(60) - Tg(30) Welch; per-run sd ratio; film - bulk at each size; substrate effect (rough - free) at each size.
Graded against the README predictions. Usage: python box.py
"""
import os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
P27, P28, P29 = "../phase27-ragged", "../phase28-energy", "../phase29-bulkmelts"
TC = np.round(np.arange(0.21, 0.80, 0.01), 3)
GRID_B = np.round(np.arange(0.30, 0.7001, 0.001), 3)
NBOOT = 1000
rng = np.random.default_rng(32)
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

# ---------------------------------------------------------------- fits (identical to Phases 28-31)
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
def welch(a, b):
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b); se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1)); hw = stats.t.ppf(0.975, df) * se
    m = a.mean() - b.mean(); return m, m - hw, m + hw

# ---------------------------------------------------------------- continuity guard
def coverage(f, L):
    Ls = open(f).read().split("\n"); i = next(k for k, l in enumerate(Ls) if l.startswith("Atoms"))
    rows = []
    for l in Ls[i + 2:]:
        if not l.strip(): break
        rows.append(l.split()[:6])
    a = np.array(rows, float); p = a[a[:, 2] == 1]
    nb = int(round(L / 5)); C = np.histogram2d(p[:, 3] % L, p[:, 4] % L, bins=nb, range=[[0, L], [0, L]])[0]
    return int((C < 0.25 * C.mean()).sum()), C.std() / C.mean()

# ---------------------------------------------------------------- data
# set -> (L, list of (cool file, glass file), cols {X, E})
def g(f): return f.replace("/cool_", "/glass_").replace(".dat", ".data")
SETS = {
    ("h6 rough", 60): ([f"data/cool_L60_h6_s{s}_e0.78_r1e-3.dat" for s in range(1, 9)], {"X": 2, "E": 6}),
    ("h6 free", 60):  ([f"data/cool_L60_h6_s{s}.dat" for s in range(1, 9)], {"X": 2, "E": 5}),
    ("h4 rough", 60): ([f"data/cool_L60_h4_s{s}_e0.78_r1e-3.dat" for s in range(1, 13)], {"X": 2, "E": 6}),
    ("h6 rough", 30): ([f"{P28}/data/cool_h6_s{s}_e0.78_r1e-3.dat" for s in range(1, 49)], {"X": 2, "E": 6}),
    ("h6 free", 30):  ([f"{P28}/data/cool_h6_s{s}.dat" for s in range(7, 31)], {"X": 2, "E": 5}),
    ("h4 rough", 30): ([f"{P27}/data/cool_h4_s{s}_e0.78_r1e-3.dat" for s in range(1, 49)], {"X": 2, "E": 6}),
}
D, DEW = {}, {}
for key, (fs, cols) in SETS.items():
    ok, bad = [], []
    for f in fs:
        if not (os.path.exists(f) and os.path.exists(g(f))): continue
        n0, cv = coverage(g(f), key[1])
        (bad if n0 > 0 else ok).append((f, n0, cv))
    D[key] = [np.loadtxt(f, ndmin=2) for f, _, _ in ok]; DEW[key] = (len(ok), bad)
BULK = [[np.loadtxt(f"{P29}/data/cool_m{m}_v{v}.dat", ndmin=2) for v in (1, 2)] for m in range(1, 17)]
BC = {"X": 2, "E": 5}
OBN = {"X": "thickness", "E": "energy"}
def tg(key, ob, mn=BASE): c = SETS[key][1][ob]; return np.array([METHODS[mn](d[:, 1], d[:, c]) for d in D[key]])
def tgb(ob, mn=BASE): return np.array([np.mean([METHODS[mn](d[:, 1], d[:, BC[ob]]) for d in pair]) for pair in BULK])
TGC = {}
def T_(key, ob, mn=BASE):
    if (key, ob, mn) not in TGC: TGC[(key, ob, mn)] = tg(key, ob, mn) if key != "bulk" else tgb(ob, mn)
    return TGC[(key, ob, mn)]
say("Phase 32: 60 × 60σ² films vs 30 × 30σ² films")
say("\n-- continuity guard (5×5σ² cells, < 25 % of mean count) --")
for key in SETS:
    n, bad = DEW[key]
    say(f"   {key[0]:8s} L{key[1]}: {n} continuous, {len(bad)} dewetted" + (" (" + ", ".join(f"{os.path.basename(f).split('_e')[0].replace('cool_', '')} empty {n0} cv {cv:.2f}" for f, n0, cv in bad) + ")" if bad else ""))

# ---------------------------------------------------------------- Tg by size
POOL = {}
def pooled(key, ob):
    if (key, ob) not in POOL:
        if key == "bulk": C = np.array([np.mean([curve(d, BC[ob], ob) for d in pair], 0) for pair in BULK])
        else: C = np.array([curve(d, SETS[key][1][ob], ob) for d in D[key]])
        POOL[(key, ob)] = (hinge_pooled(C.mean(0)[None])[0], hinge_pooled(C[rng.integers(0, len(C), (NBOOT, len(C)))].mean(1)))
    return POOL[(key, ob)]
say("\n-- Tg by box size: film − bulk at L 30 and 60 | Tg(60) − Tg(30) per run [95 %] | pooled | sd ratio --")
RES = {}
for name in ("h6 rough", "h6 free", "h4 rough"):
    for ob in ("X", "E"):
        a60, a30 = T_((name, 60), ob), T_((name, 30), ob)
        if len(a60) < 2: say(f"   {name} {OBN[ob]}: too few L60 runs ({len(a60)})"); continue
        b = T_("bulk", ob); w60, w30, dL = welch(a60, b), welch(a30, b), welch(a60, a30)
        p60, p30 = pooled((name, 60), ob), pooled((name, 30), ob); lo, hi = pci(p60[1] - p30[1])
        mv = [T_((name, 60), ob, mn).mean() - T_("bulk", ob, mn).mean() for mn in METHODS]
        sg = "all < 0" if max(mv) < 0 else "all > 0" if min(mv) > 0 else "mixed"
        RES[(name, ob)] = dict(w60=w60, w30=w30, dL=dL, dLp=(p60[0] - p30[0], lo, hi), ratio=a60.std(ddof=1) / a30.std(ddof=1), sg=sg, n=(len(a60), len(a30)))
        say(f"   {name:8s} {OBN[ob]:9s} −bulk: L30 {w30[0]:+.4f} [{w30[1]:+.4f}, {w30[2]:+.4f}]  L60 {w60[0]:+.4f} [{w60[1]:+.4f}, {w60[2]:+.4f}] ({sg})"
            f" | 60−30 {dL[0]:+.4f} [{dL[1]:+.4f}, {dL[2]:+.4f}] | pooled {p60[0]-p30[0]:+.4f} [{lo:+.4f}, {hi:+.4f}]"
            f" | sd {a60.std(ddof=1):.4f}/{a30.std(ddof=1):.4f} = {RES[(name, ob)]['ratio']:.2f} (n {len(a60)}/{len(a30)})")

# ---------------------------------------------------------------- substrate effect at each size
say("\n-- substrate effect rough − free (h6), difference of means, bootstrap over runs --")
SUB = {}
for ob in ("X", "E"):
    r60, f60, r30, f30 = T_(("h6 rough", 60), ob), T_(("h6 free", 60), ob), T_(("h6 rough", 30), ob), T_(("h6 free", 30), ob)
    if min(len(r60), len(f60)) < 2: continue
    bs = lambda a, n: a[rng.integers(0, len(a), (n, len(a)))].mean(1)
    B = 10000; d60 = bs(r60, B) - bs(f60, B); d30 = bs(r30, B) - bs(f30, B); dd = d60 - d30
    SUB[ob] = (r60.mean() - f60.mean(), r30.mean() - f30.mean(), (r60.mean() - f60.mean()) - (r30.mean() - f30.mean()), *pci(dd))
    say(f"   {OBN[ob]:9s} L60 {SUB[ob][0]:+.4f}   L30 {SUB[ob][1]:+.4f}   change {SUB[ob][2]:+.4f} [{SUB[ob][3]:+.4f}, {SUB[ob][4]:+.4f}]")

# ---------------------------------------------------------------- grading
say("\n== Grading ==")
def get(k, f, default=None): return RES[k][f] if k in RES else default
g1 = all((n, "E") in RES and abs(RES[(n, "E")]["dL"][0]) <= 0.01 and RES[(n, "E")]["dL"][1] <= 0 <= RES[(n, "E")]["dL"][2] for n in ("h6 rough", "h6 free"))
say("1. 5σ energy Tg independent of box size: " + "; ".join(f"{n} {get((n, 'E'), 'dL', (np.nan,)*3)[0]:+.4f} [{get((n, 'E'), 'dL', (np.nan,)*3)[1]:+.4f}, {get((n, 'E'), 'dL', (np.nan,)*3)[2]:+.4f}]" for n in ("h6 rough", "h6 free")) + f" (|.| ≤ 0.01, CI ∋ 0) -> {'PASS' if g1 else 'FAIL'}")
g2 = all((n, "E") in RES and 0.35 <= RES[(n, "E")]["ratio"] <= 0.7 for n in ("h6 rough", "h6 free"))
say(f"2. self-averaging (energy sd ratio 60/30 in [0.35, 0.7]): " + ", ".join(f"{n} {get((n, 'E'), 'ratio', np.nan):.2f}" for n in ("h6 rough", "h6 free")) + f" -> {'PASS' if g2 else 'FAIL'}")
g3 = "E" in SUB and abs(SUB["E"][2]) <= 0.015 and SUB["E"][3] <= 0 <= SUB["E"][4]
say(f"3. substrate effect unchanged by energy: change {SUB.get('E', (np.nan,)*5)[2]:+.4f} [{SUB.get('E', (np.nan,)*5)[3]:+.4f}, {SUB.get('E', (np.nan,)*5)[4]:+.4f}] (|.| ≤ 0.015, CI ∋ 0) -> {'PASS' if g3 else 'FAIL'}")
nd = len(DEW[("h4 rough", 60)][1]); g4 = nd >= 2
say(f"4. 4σ films dewet in the big box too: {nd}/{DEW[('h4 rough', 60)][0] + nd} at L60 (≥ 2) vs {len(DEW[('h4 rough', 30)][1])}/{DEW[('h4 rough', 30)][0] + len(DEW[('h4 rough', 30)][1])} at L30 -> {'PASS' if g4 else 'FAIL'}")
g5 = all((n, "X") in RES and RES[(n, "X")]["dL"][1] <= 0 <= RES[(n, "X")]["dL"][2] for n in ("h6 rough", "h6 free"))
say("5. 5σ thickness Tg independent of box size: " + "; ".join(f"{n} {get((n, 'X'), 'dL', (np.nan,)*3)[0]:+.4f} [{get((n, 'X'), 'dL', (np.nan,)*3)[1]:+.4f}, {get((n, 'X'), 'dL', (np.nan,)*3)[2]:+.4f}]" for n in ("h6 rough", "h6 free")) + f" (CI ∋ 0) -> {'PASS' if g5 else 'FAIL'}")
if ("h4 rough", "E") in RES and RES[("h4 rough", "E")]["n"][0] >= 3:
    d = RES[("h4 rough", "E")]["dL"]; g5 = d[1] <= 0 <= d[2]
    say(f"6. continuous 4σ films, energy Tg(60) − Tg(30) {d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}] (CI ∋ 0) -> {'PASS' if g5 else 'FAIL'}")
else:
    say("6. continuous 4σ films: fewer than 3 continuous at L60 -> ungradeable")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cols = {"h6 rough": "#2a6fb0", "h6 free": "#c4622d", "h4 rough": "#7a5aa6"}
for i, ob in enumerate(("X", "E")):
    a = ax[i]
    for j, name in enumerate(("h6 rough", "h6 free", "h4 rough")):
        if (name, ob) not in RES: continue
        r = RES[(name, ob)]; b = T_("bulk", ob).mean()
        for k, (L, w) in enumerate(((30, r["w30"]), (60, r["w60"]))):
            x = j + (k - 0.5) * 0.3
            a.errorbar(x, w[0], yerr=[[w[0] - w[1]], [w[2] - w[0]]], fmt="o" if L == 30 else "s", mfc="white" if L == 30 else cols[name], color=cols[name], capsize=3,
                       label=f"L = {L}σ" if j == 0 else None)
            y = T_((name, L), ob) - b; a.plot(np.full(len(y), x + 0.08) + rng.uniform(0, 0.04, len(y)), y, ".", ms=3, color=cols[name], alpha=0.35)
    a.axhline(0, color="k", lw=0.8); a.set_xticks(range(3)); a.set_xticklabels(["h6 rough", "h6 free", "h4 rough"])
    a.set_ylabel(f"film Tg − bulk Tg ({OBN[ob]})"); a.set_title(f"({'ab'[i]}) {OBN[ob]}: open L 30σ, filled L 60σ (95 %)"); a.legend(fontsize=8)
a = ax[2]
f = [p for p in sorted(os.listdir("data")) if p.startswith("glass_L60_h4") and p.endswith(".data")]
if f:
    worst = max(f, key=lambda p: coverage("data/" + p, 60)[1])
    Ls = open("data/" + worst).read().split("\n"); i0 = next(k for k, l in enumerate(Ls) if l.startswith("Atoms")); rows = []
    for l in Ls[i0 + 2:]:
        if not l.strip(): break
        rows.append(l.split()[:6])
    p = np.array(rows, float); p = p[p[:, 2] == 1]
    a.hist2d(p[:, 3] % 60, p[:, 4] % 60, bins=60, cmap="Greys"); a.set_aspect("equal")
    a.set_title(f"(c) least uniform 4σ film at L 60σ\n{worst.replace('glass_', '').replace('.data', '')}, cv {coverage('data/' + worst, 60)[1]:.2f}")
fig.tight_layout(); fig.savefig("figures/box.png", dpi=130)
with open("logs/box_analysis.out", "w") as f: f.write("\n".join(LOG) + "\n")
