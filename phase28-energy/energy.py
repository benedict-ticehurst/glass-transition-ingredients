"""Phase 28: Tg by thickness and by potential energy in the same runs.
Arms: free / rough eps 0.78 films at h20, h10, h6; Phase 25's 5 sigma frozen-layer films ("under"); fixed-area bulk.
- reproducibility vs the original cooling files;
- per-seed hinge Tg (T <= 0.8, grid 0.25-0.75; Welch) and pooled-curve hinge Tg (grid 0.30-0.70 step 0.001; bootstrap);
- fit-method sign rule: film - bulk with 5 methods (REVIEW.md item 1), a sign claim needs all 5 to agree;
- secondary energy: polymer-polymer pair energy only;
- PE layer profiles (1 sigma slabs): pooled energy Tg of interior and surface slabs of the h20 films.
Graded against the README predictions. Usage: python energy.py
"""
import os
import numpy as np
from scipy import stats

os.chdir(os.path.dirname(os.path.abspath(__file__)))
TC = np.round(np.arange(0.21, 0.80, 0.01), 3)
GRID_B = np.round(np.arange(0.30, 0.7001, 0.001), 3)
NBOOT = 1000
rng = np.random.default_rng(28)
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

# ---------------------------------------------------------------- fits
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
# vectorised pooled hinge on the fixed TC grid
_P = []
for Tb in GRID_B:
    x = TC - Tb; A = np.column_stack([np.ones_like(TC), x, np.maximum(x, 0)]); _P.append(A @ np.linalg.pinv(A))
_P = np.array(_P)                                        # (nb, nT, nT)
def hinge_pooled(Y):
    """Y: (n_curves, nT) -> best Tb per curve"""
    R = Y[None, :, :] - np.einsum("bij,nj->bni", _P, Y)
    return GRID_B[np.argmin((R ** 2).sum(-1), axis=0)]

# ---------------------------------------------------------------- data
# columns: (thickness/Lz, total PE per bead, pair energy among polymer / mobile beads)
COLS = {"rough": (2, 6, 7), "free": (2, 5, 6), "under": (2, 6, 7), "bulk": (2, 5, 6)}
def fname(arm, h, s):
    return {"rough": f"data/cool_{h}_s{s}_e0.78_r1e-3.dat", "free": f"data/cool_{h}_s{s}.dat",
            "under": f"data/cool_h9.5_s{s}_m4600.dat", "bulk": f"data/cool_bulkuni_s{s}.dat"}[arm]
def original(arm, h, s):
    if arm == "rough":
        if h == "h6":
            return (f"../phase08-rough/data/cool_h6_s{s}_e0.78_r1e-3.dat" if s <= 3 else f"../phase17-thin/data/cool_h6_s{s}_e0.78_r1e-3.dat" if s <= 6
                    else f"../phase21-thin-stats/data/cool_h6_s{s}_e0.78_r1e-3.dat" if s <= 30 else f"../phase25-under/data/cool_h6_s{s}_e0.78_r1e-3.dat")
        if h == "h10": return f"../phase08-rough/data/cool_h10_s{s}_e0.78_r1e-3.dat"
        return None
    if arm == "free":
        if h == "h6": return f"../phase21-thin-stats/data/cool_h6_s{s}.dat"
        return f"../phase03-films/data/cool_{h}_s{s}.dat"
    if arm == "under": return f"../phase25-under/data/cool_h9.5_s{s}_under.dat"
    return f"../phase03-films/data/cool_bulkuni_s{s}.dat" if s <= 6 else f"../phase21-thin-stats/data/cool_bulkuni_s{s}.dat"
ARMS = {("free", "h20"): range(1, 10), ("rough", "h20"): range(1, 10), ("free", "h10"): range(1, 13), ("rough", "h10"): range(1, 13),
        ("free", "h6"): range(7, 31), ("rough", "h6"): range(1, 49), ("under", "h6"): range(1, 49), ("bulk", "-"): range(1, 19)}
RAW, REP = {}, {}
for (arm, h), seeds in ARMS.items():
    for s in seeds:
        f = fname(arm, h, s)
        if not (os.path.exists(f) and os.path.exists(f.replace("/cool_", "/glass_").replace(".dat", ".data"))): continue
        d = np.loadtxt(f, ndmin=2); RAW[(arm, h, s)] = d
        o = original(arm, h, s)
        if o and os.path.exists(o):
            d0 = np.loadtxt(o, ndmin=2)
            REP[(arm, h, s)] = d.shape[0] == d0.shape[0] and np.abs(d[:, 1:3] - d0[:, 1:3]).max() == 0
S = lambda arm, h: [s for s in ARMS[(arm, h)] if (arm, h, s) in RAW]
OBS = {"X": 0, "E": 1, "P": 2}                       # thickness, total energy, pair energy
TG = {}                                              # (obs, method, arm, h, s) -> Tg
for (arm, h, s), d in RAW.items():
    T = d[:, 1]
    for ob, k in OBS.items():
        y = d[:, COLS[arm][k]]
        for mn, fn in METHODS.items():
            if ob != "X" and mn != BASE and ob == "P": continue          # pair energy: baseline method only
            TG[(ob, mn, arm, h, s)] = fn(T, y)
def v(ob, arm, h, mn=BASE):
    return np.array([TG[(ob, mn, arm, h, s)] for s in S(arm, h)])
def curves(ob, arm, h):
    out = []
    for s in S(arm, h):
        d = RAW[(arm, h, s)]; o = np.argsort(d[:, 1]); y = np.interp(TC, d[o, 1], d[o, COLS[arm][OBS[ob]]])
        out.append(y / y[-1] if ob == "X" else y - y[-1])
    return np.array(out)
POOL = {}
def pooled(ob, arm, h):
    if (ob, arm, h) not in POOL:
        C = curves(ob, arm, h); tg = hinge_pooled(C.mean(0)[None])[0]
        idx = rng.integers(0, len(C), (NBOOT, len(C)))
        POOL[(ob, arm, h)] = (tg, hinge_pooled(C[idx].mean(1)))
    return POOL[(ob, arm, h)]
def welch(a, b):
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b); se = np.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1)); hw = stats.t.ppf(0.975, df) * se
    m = a.mean() - b.mean(); return m, se, m - hw, m + hw
def paired(a, b):
    d = a - b; hw = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d)); return d.mean(), d.mean() - hw, d.mean() + hw
pci = lambda a: np.percentile(a, [2.5, 97.5])
def shift(ob, arm, h):
    """film - bulk: per-seed Welch, pooled with bootstrap interval"""
    w = welch(v(ob, arm, h), v(ob, "bulk", "-"))
    pa, pb = pooled(ob, arm, h), pooled(ob, "bulk", "-"); lo, hi = pci(pa[1] - pb[1])
    return w, (pa[0] - pb[0], lo, hi)

# ---------------------------------------------------------------- report
say("Phase 28: thickness vs energy Tg in the same runs")
say("runs: " + "  ".join(f"{a}/{h} {len(S(a, h))}" for a, h in ARMS))
say(f"reproducible vs originals: {sum(REP.values())} / {len(REP)}" +
    ("" if all(REP.values()) else "   NOT: " + " ".join(f"{a}/{h}/s{s}" for (a, h, s), ok in REP.items() if not ok)))
for a, h in ARMS:
    n = [k for k in REP if k[:2] == (a, h)]
    if n: say(f"   {a}/{h}: {sum(REP[k] for k in n)} / {len(n)} with originals")
HEFF = {(a, h): np.mean([np.interp(0.79, np.sort(RAW[(a, h, s)][:, 1]), RAW[(a, h, s)][np.argsort(RAW[(a, h, s)][:, 1]), 2]) for s in S(a, h)])
        for a, h in ARMS if S(a, h)}
say("\n-- bulk --")
for ob, lab in (("X", "volume (Lz)"), ("E", "total PE"), ("P", "pair PE")):
    a = v(ob, "bulk", "-"); say(f"   {lab:12s} Tg {a.mean():.4f} ± {a.std(ddof=1)/np.sqrt(len(a)):.4f} (sd {a.std(ddof=1):.4f})  pooled {pooled(ob, 'bulk', '-')[0]:.3f}")
SH = {}
say("\n-- film − bulk (baseline method): per seed [95 %] | pooled [95 %] --")
for a, h in [k for k in ARMS if k[0] != "bulk"]:
    if not S(a, h): continue
    for ob in ("X", "E", "P"):
        w, p = shift(ob, a, h); SH[(ob, a, h)] = (w, p)
        say(f"   {a:5s} {h:3s} (h_eff {HEFF[(a, h)]:5.2f}) {'thick' if ob == 'X' else 'energy' if ob == 'E' else 'pairE':6s} "
            f"{w[0]:+.4f} [{w[2]:+.4f}, {w[3]:+.4f}] (sd {v(ob, a, h).std(ddof=1):.3f}) | {p[0]:+.4f} [{p[1]:+.4f}, {p[2]:+.4f}]")
say("\n-- fit-method sign rule (film − bulk central value, 5 methods) --")
SIGN = {}
for a, h in [k for k in ARMS if k[0] != "bulk"]:
    if not S(a, h): continue
    for ob in ("X", "E"):
        vals = [v(ob, a, h, mn).mean() - v(ob, "bulk", "-", mn).mean() for mn in METHODS]
        sg = "all < 0" if max(vals) < 0 else "all > 0" if min(vals) > 0 else "mixed"
        SIGN[(ob, a, h)] = sg
        say(f"   {a:5s} {h:3s} {'thick ' if ob == 'X' else 'energy'} " + " ".join(f"{x:+.3f}" for x in vals) + f"   -> {sg}")

say("\n-- substrate effect rough − free, seed-paired --")
SUB = {}
for h in ("h6", "h10", "h20"):
    ss = [s for s in S("rough", h) if s in S("free", h)]
    if len(ss) < 3: continue
    r = {}
    for ob in ("X", "E"):
        a = np.array([TG[(ob, BASE, "rough", h, s)] for s in ss]); b = np.array([TG[(ob, BASE, "free", h, s)] for s in ss])
        r[ob] = paired(a, b)
    SUB[h] = r
    say(f"   {h:3s} (n {len(ss)}): thickness {r['X'][0]:+.4f} [{r['X'][1]:+.4f}, {r['X'][2]:+.4f}]   energy {r['E'][0]:+.4f} [{r['E'][1]:+.4f}, {r['E'][2]:+.4f}]   diff {r['E'][0]-r['X'][0]:+.4f}")

say("\n-- frozen layer (5σ) − plain h6 --")
UP = {ob: welch(v(ob, "under", "h6"), v(ob, "rough", "h6")) for ob in ("X", "E", "P")}
for ob in ("X", "E", "P"):
    pa, pb = pooled(ob, "under", "h6"), pooled(ob, "rough", "h6"); lo, hi = pci(pa[1] - pb[1])
    say(f"   {'thick' if ob == 'X' else 'energy' if ob == 'E' else 'pairE':6s} per seed {UP[ob][0]:+.4f} [{UP[ob][2]:+.4f}, {UP[ob][3]:+.4f}]   pooled {pa[0]-pb[0]:+.4f} [{lo:+.4f}, {hi:+.4f}]")

# ---------------------------------------------------------------- layer profiles (h20)
def read_lay(f):
    """-> timesteps (nb,), per-block arrays of chunk id, count, pe"""
    blocks = []
    with open(f) as g:
        lines = [l for l in g if not l.startswith("#")]
    i = 0
    while i < len(lines):
        p = lines[i].split()
        if len(p) == 3:
            ts, n = int(p[0]), int(p[1]); rows = np.array([l.split() for l in lines[i + 1:i + 1 + n]], float)
            blocks.append((ts, rows)); i += n + 1
        else: i += 1
    return blocks
def layer_curves(arm, s):
    d = RAW[(arm, "h20", s)]; blocks = read_lay(f"data/lay_{RAW_NAME(arm, s)}.dat")
    tmap = dict(zip(d[:, 0].astype(int), d[:, 1]))
    T, inter, surf = [], [], []
    for ts, r in blocks:
        if ts not in tmap: continue
        cnt, pe = r[:, 1], r[:, 3]
        occ = np.where(cnt > 0)[0]
        if len(occ) == 0: continue
        dens_int = np.median(cnt[occ])
        filled = np.where(cnt >= 0.25 * dens_int)[0]
        top, bot = filled.max(), filled.min()
        if arm == "rough": bot = 0                   # slab 1 = first slab above the crystal
        ii = [k for k in filled if k - bot >= 3 and top - k >= 3]
        T.append(tmap[ts]); inter.append(np.average(pe[ii], weights=cnt[ii])); surf.append(pe[top])
    T = np.array(T); o = np.argsort(T)
    return np.interp(TC, T[o], np.array(inter)[o]), np.interp(TC, T[o], np.array(surf)[o])
RAW_NAME = lambda arm, s: f"h20_s{s}_e0.78_r1e-3" if arm == "rough" else f"h20_s{s}"
LAY = {}
say("\n-- h20 layer energy Tg (pooled over seeds) vs bulk energy Tg --")
tbE = pooled("E", "bulk", "-")
for arm in ("free", "rough"):
    ss = [s for s in S(arm, "h20") if os.path.exists(f"data/lay_{RAW_NAME(arm, s)}.dat")]
    if len(ss) < 3: continue
    I, U = zip(*[layer_curves(arm, s) for s in ss]); I = np.array(I); U = np.array(U)
    I -= I[:, -1:]; U -= U[:, -1:]
    ti, tu = hinge_pooled(I.mean(0)[None])[0], hinge_pooled(U.mean(0)[None])[0]
    bi = hinge_pooled(I[rng.integers(0, len(I), (NBOOT, len(I)))].mean(1)); bu = hinge_pooled(U[rng.integers(0, len(U), (NBOOT, len(U)))].mean(1))
    di, du = pci(bi - tbE[1]), pci(bu - tbE[1])
    LAY[arm] = (ti - tbE[0], di, tu - tbE[0], du, I.mean(0), U.mean(0))
    say(f"   {arm:5s} (n {len(ss)}): interior {ti - tbE[0]:+.4f} [{di[0]:+.4f}, {di[1]:+.4f}]   top surface slab {tu - tbE[0]:+.4f} [{du[0]:+.4f}, {du[1]:+.4f}]")

# ---------------------------------------------------------------- grading
say("\n== Grading ==")
groups = {"free h6 7-30": ("free", "h6"), "rough h6 1-48": ("rough", "h6"), "under 1-48": ("under", "h6"),
          "free h10 1-6": ("free", "h10"), "rough h10 1-3": ("rough", "h10"), "free h20 1-3": ("free", "h20"), "bulk 1-18": ("bulk", "-")}
lim = {"free h10 1-6": 6, "rough h10 1-3": 3, "free h20 1-3": 3}
tot = ok = 0
for lab, (a, h) in groups.items():
    ks = [k for k in REP if k[:2] == (a, h) and k[2] <= lim.get(lab, 99)]
    tot += len(ks); ok += sum(REP[k] for k in ks)
g1 = ok == tot and tot > 0
say(f"1. reproducible {ok} / {tot} of the listed sets -> {'PASS' if g1 else 'FAIL'}")
c = {h: SH[("E", "free", h)] for h in ("h6", "h10", "h20") if ("E", "free", h) in SH}
g2 = all(c[h][0][3] < 0 and c[h][1][2] < 0 for h in ("h6", "h10")) and abs(c["h6"][0][0]) > abs(c["h10"][0][0]) > abs(c["h20"][0][0])
say(f"2. free − bulk energy: h6 {c['h6'][0][0]:+.4f} (upper {c['h6'][0][3]:+.4f} / pooled {c['h6'][1][2]:+.4f}), h10 {c['h10'][0][0]:+.4f} "
    f"(upper {c['h10'][0][3]:+.4f} / {c['h10'][1][2]:+.4f}), h20 {c['h20'][0][0]:+.4f} -> {'PASS' if g2 else 'FAIL'}")
w, p = SH[("E", "rough", "h6")]
g3 = w[3] < 0 and p[2] < 0 and -0.05 <= w[0] <= -0.015
say(f"3. rough h6 − bulk energy {w[0]:+.4f} [{w[2]:+.4f}, {w[3]:+.4f}], pooled {p[0]:+.4f} [{p[1]:+.4f}, {p[2]:+.4f}] (< 0 both, centre in [−0.05, −0.015]) -> {'PASS' if g3 else 'FAIL'}")
g4 = all(abs(SUB[h]["E"][0] - SUB[h]["X"][0]) <= 0.015 for h in ("h6", "h10"))
say(f"4. rough − free, energy − thickness: h6 {SUB['h6']['E'][0]-SUB['h6']['X'][0]:+.4f}, h10 {SUB['h10']['E'][0]-SUB['h10']['X'][0]:+.4f} (|.| <= 0.015) -> {'PASS' if g4 else 'FAIL'}")
gap = {h: SH[("E", "rough", h)][0][0] - SH[("X", "rough", h)][0][0] for h in ("h6", "h20")}
g5 = abs(gap["h20"]) <= 0.01 and abs(gap["h6"]) > abs(gap["h20"])
say(f"5. rough energy − thickness shift: h20 {gap['h20']:+.4f} (|.| <= 0.01), h6 {gap['h6']:+.4f} (larger) -> {'PASS' if g5 else 'FAIL'}")
g6 = bool(LAY) and all(abs(LAY[a][0]) <= 0.01 and LAY[a][2] < -0.03 for a in LAY)
say(f"6. h20 layers: " + ", ".join(f"{a} interior {LAY[a][0]:+.4f}, surface {LAY[a][2]:+.4f}" for a in LAY) + f" -> {'PASS' if g6 else 'FAIL'}")
g7 = UP["E"][2] > 0
say(f"7. frozen layer − plain h6 energy {UP['E'][0]:+.4f} [{UP['E'][2]:+.4f}, {UP['E'][3]:+.4f}] (lower > 0) -> {'PASS' if g7 else 'FAIL'}")

# ---------------------------------------------------------------- figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, CF, CR, CU = "#333333", "#d9822b", "#2171b5", "#6a51a3"
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
for arm, c in (("free", CF), ("rough", CR)):
    for ob, mk, ls in (("X", "o", "-"), ("E", "s", "--")):
        hs = [h for h in ("h6", "h10", "h20") if (ob, arm, h) in SH]
        x = [HEFF[(arm, h)] for h in hs]; y = [SH[(ob, arm, h)][0][0] for h in hs]; e = [SH[(ob, arm, h)][0][0] - SH[(ob, arm, h)][0][2] for h in hs]
        ax[0].errorbar(x, y, yerr=e, fmt=mk + ls, color=c, mfc=c if ob == "X" else "white", capsize=3, lw=1.5,
                       label=f"{arm}, {'thickness' if ob == 'X' else 'energy'}")
ax[0].axhline(0, color=INK, lw=1); ax[0].set_xlabel("film thickness at T = 0.79 (σ)"); ax[0].set_ylabel("film Tg − bulk Tg (same observable)")
ax[0].set_title("(a) two observables, same runs (95 %)"); ax[0].legend(fontsize=8)
for arm, c in (("free", CF), ("rough", CR)):
    if arm in LAY:
        ax[1].plot(TC, LAY[arm][4], "-", color=c, lw=2, label=f"{arm} h20 interior (Tg − bulk {LAY[arm][0]:+.3f})")
        ax[1].plot(TC, LAY[arm][5], ":", color=c, lw=2, label=f"{arm} h20 top surface slab ({LAY[arm][2]:+.3f})")
Cb = curves("E", "bulk", "-").mean(0); ax[1].plot(TC, Cb, "--", color=INK, lw=1.5, label="bulk")
ax[1].set_xlabel("T"); ax[1].set_ylabel("PE per bead − PE(0.79)"); ax[1].set_title("(b) where the energy changes (h20, seed mean)"); ax[1].legend(fontsize=7)
lab = [("plain\nthickness", v("X", "rough", "h6") - v("X", "bulk", "-").mean(), "0.55"), ("frozen layer\nthickness", v("X", "under", "h6") - v("X", "bulk", "-").mean(), "#bcbddc"),
       ("plain\nenergy", v("E", "rough", "h6") - v("E", "bulk", "-").mean(), INK), ("frozen layer\nenergy", v("E", "under", "h6") - v("E", "bulk", "-").mean(), CU)]
for i, (l, a, c) in enumerate(lab):
    ax[2].scatter(i + (rng.random(len(a)) - 0.5) * 0.25, a, s=9, color=c, alpha=0.5, lw=0)
    hw = stats.t.ppf(0.975, len(a) - 1) * a.std(ddof=1) / np.sqrt(len(a)); ax[2].errorbar(i + 0.32, a.mean(), yerr=hw, fmt="o", color=c, capsize=4, lw=2)
ax[2].axhline(0, color=INK, lw=1); ax[2].set_xticks(range(4), [l[0] for l in lab], fontsize=8)
ax[2].set_ylabel("film Tg − bulk Tg (same observable)"); ax[2].set_title("(c) 5σ films: plain crystal vs frozen layer")
fig.tight_layout(); fig.savefig("figures/energy.png", dpi=130)
with open("energy_summary.csv", "w") as f:
    f.write("observable,arm,h,h_eff,per_seed,lo95,hi95,pooled,plo95,phi95,sign_rule\n")
    for (ob, a, h), (w, p) in SH.items():
        f.write(f"{ob},{a},{h},{HEFF[(a, h)]:.2f},{w[0]:.4f},{w[2]:.4f},{w[3]:.4f},{p[0]:.4f},{p[1]:.4f},{p[2]:.4f},{SIGN.get((ob, a, h), '')}\n")
open("logs/energy_analysis.out", "w").write("\n".join(LOG) + "\n")
