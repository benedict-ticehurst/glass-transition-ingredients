"""Phase 29: is the single-melt bulk reference biased?
16 independent N = 50 melts (Phase 1 protocol), each cooled at fixed area with velocity seeds 1 and 2 (same input as
Phase 28's bulk). Compared with the 18 Phase 28 bulk runs, which all start from the one Phase 1 melt.
- Tg by volume (Lz, col 2) and potential energy (col 5): hinge T <= 0.8 (grid 0.25-0.75) per run + the 4 alternative
  fit methods of REVIEW.md item 1; pooled-curve hinge (bootstrap over melts / seeds).
- Reference bias: new (mean of melt means, n = 16) - old (18 seeds), Welch.
- Variance: one-way ANOVA (melts, 2 runs each): within-melt sd, between-melt variance component, F test.
- Phase 28 re-referenced: film - bulk with the new bulk (per seed Welch vs melt means; pooled; sign rule).
Graded against the README predictions. Usage: python bulkmelts.py
"""
import os, re
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
P28 = "../phase28-energy"
TC = np.round(np.arange(0.21, 0.80, 0.01), 3)
GRID_B = np.round(np.arange(0.30, 0.7001, 0.001), 3)
NBOOT = 1000
rng = np.random.default_rng(29)
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

# ---------------------------------------------------------------- fits (identical to phase28-energy/energy.py)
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

# ---------------------------------------------------------------- data
COLB = {"X": 2, "E": 5}                                   # bulk: Lz, PE per bead
NEW = {}                                                  # (m, v) -> array
for m in range(1, 17):
    for v in (1, 2):
        f = f"data/cool_m{m}_v{v}.dat"
        if os.path.exists(f) and os.path.exists(f"data/glass_m{m}_v{v}.data"): NEW[(m, v)] = np.loadtxt(f, ndmin=2)
MELTS = [m for m in range(1, 17) if (m, 1) in NEW and (m, 2) in NEW]
OLD = {s: np.loadtxt(f"{P28}/data/cool_bulkuni_s{s}.dat", ndmin=2) for s in range(1, 19)}
TGN = {(ob, mn, m, v): fn(d[:, 1], d[:, COLB[ob]]) for (m, v), d in NEW.items() for ob in COLB for mn, fn in METHODS.items()}
TGO = {(ob, mn, s): fn(d[:, 1], d[:, COLB[ob]]) for s, d in OLD.items() for ob in COLB for mn, fn in METHODS.items()}
def melt_means(ob, mn=BASE): return np.array([(TGN[(ob, mn, m, 1)] + TGN[(ob, mn, m, 2)]) / 2 for m in MELTS])
def old(ob, mn=BASE): return np.array([TGO[(ob, mn, s)] for s in OLD])

say("Phase 29: independent bulk melts vs the single-melt reference")
say(f"runs: new {len(NEW)}/32 ({len(MELTS)} melts with both seeds), old 18")

# density check: rho at T = 0.79 (structure of the new melts)
rho = lambda d: 10000 / np.interp(0.79, np.sort(d[:, 1]), d[np.argsort(d[:, 1]), 4])
rn = np.array([(rho(NEW[(m, 1)]) + rho(NEW[(m, 2)])) / 2 for m in MELTS]); ro = np.array([rho(d) for d in OLD.values()])
say(f"density at T = 0.79: new {rn.mean():.4f} ± {rn.std(ddof=1)/np.sqrt(len(rn)):.4f}, old {ro.mean():.4f} ± {ro.std(ddof=1)/np.sqrt(len(ro)):.4f}")

# ---------------------------------------------------------------- 1. reference bias
say(f"\n-- bulk Tg: new ({len(MELTS)} melt means) vs old (18 seeds of one melt) --")
BIAS, POOLB = {}, {}
for ob, lab in (("X", "volume"), ("E", "energy")):
    a, b = melt_means(ob), old(ob); w = welch(a, b); BIAS[ob] = w
    # pooled curves: new = mean over melts of the melt-mean curve; bootstrap over melts; old bootstrap over seeds
    Cn = np.array([(curve(NEW[(m, 1)], COLB[ob], ob) + curve(NEW[(m, 2)], COLB[ob], ob)) / 2 for m in MELTS])
    Co = np.array([curve(d, COLB[ob], ob) for d in OLD.values()])
    tn, to = hinge_pooled(Cn.mean(0)[None])[0], hinge_pooled(Co.mean(0)[None])[0]
    bn = hinge_pooled(Cn[rng.integers(0, len(Cn), (NBOOT, len(Cn)))].mean(1))
    bo = hinge_pooled(Co[rng.integers(0, len(Co), (NBOOT, len(Co)))].mean(1))
    POOLB[ob] = (tn, bn, to, bo)
    lo, hi = pci(bn - bo)
    say(f"   {lab:6s} new {a.mean():.4f} ± {a.std(ddof=1)/np.sqrt(len(a)):.4f}   old {b.mean():.4f} ± {b.std(ddof=1)/np.sqrt(len(b)):.4f}"
        f"   new − old {w[0]:+.4f} [{w[1]:+.4f}, {w[2]:+.4f}]   pooled {tn:.3f} vs {to:.3f}: {tn-to:+.4f} [{lo:+.4f}, {hi:+.4f}]")
say("   by fit method (new − old, central):")
for ob in COLB:
    say(f"     {'volume' if ob == 'X' else 'energy'}: " + "  ".join(f"{melt_means(ob, mn).mean() - old(ob, mn).mean():+.4f}" for mn in METHODS))

# ---------------------------------------------------------------- 2. variance components
say("\n-- variance: one-way ANOVA over melts (2 velocity seeds each) --")
VAR = {}
for ob, lab in (("X", "volume"), ("E", "energy")):
    Y = np.array([[TGN[(ob, BASE, m, 1)], TGN[(ob, BASE, m, 2)]] for m in MELTS]); k = len(Y)
    msw = ((Y - Y.mean(1, keepdims=True)) ** 2).sum() / k              # df = k(2-1)
    msb = 2 * ((Y.mean(1) - Y.mean()) ** 2).sum() / (k - 1)
    F = msb / msw; p = stats.f.sf(F, k - 1, k)
    sb2 = max(0.0, (msb - msw) / 2)
    sd_all, sd_old = Y.ravel().std(ddof=1), old(ob).std(ddof=1)
    VAR[ob] = (F, p, np.sqrt(msw), np.sqrt(sb2), sd_all, sd_old)
    say(f"   {lab:6s} within-melt sd {np.sqrt(msw):.4f}  between-melt sd {np.sqrt(sb2):.4f}  F {F:.2f} (p {p:.3f})"
        f"   sd all new runs {sd_all:.4f} vs old {sd_old:.4f} (ratio {sd_all/sd_old:.2f})")

# ---------------------------------------------------------------- 3. Phase 28 re-referenced
say("\n-- Phase 28 film − bulk, old reference -> new reference (per seed Welch | pooled) --")
COLF = {"rough": {"X": 2, "E": 6}, "free": {"X": 2, "E": 5}, "under": {"X": 2, "E": 6}}
FN = {"rough": lambda h, s: f"{P28}/data/cool_{h}_s{s}_e0.78_r1e-3.dat", "free": lambda h, s: f"{P28}/data/cool_{h}_s{s}.dat",
      "under": lambda h, s: f"{P28}/data/cool_h9.5_s{s}_m4600.dat"}
FARMS = {("free", "h20"): range(1, 10), ("rough", "h20"): range(1, 10), ("free", "h10"): range(1, 13), ("rough", "h10"): range(1, 13),
         ("free", "h6"): range(7, 31), ("rough", "h6"): range(1, 49), ("under", "h6"): range(1, 49)}
FD = {k: [np.loadtxt(FN[k[0]](k[1], s), ndmin=2) for s in ss] for k, ss in FARMS.items()}
RE, SGN = {}, {}
for (arm, h), ds in FD.items():
    for ob in ("X", "E"):
        col = COLF[arm][ob]
        f = {mn: np.array([fn(d[:, 1], d[:, col]) for d in ds]) for mn, fn in METHODS.items()}
        wo, wn = welch(f[BASE], old(ob)), welch(f[BASE], melt_means(ob))
        C = np.array([curve(d, col, ob) for d in ds]); tf = hinge_pooled(C.mean(0)[None])[0]
        bf = hinge_pooled(C[rng.integers(0, len(C), (NBOOT, len(C)))].mean(1))
        tn, bn, to, bo = POOLB[ob]; lo, hi = pci(bf - bn)
        vals = [f[mn].mean() - melt_means(ob, mn).mean() for mn in METHODS]
        sg = "all < 0" if max(vals) < 0 else "all > 0" if min(vals) > 0 else "mixed"
        RE[(ob, arm, h)] = (wo, wn, (tf - tn, lo, hi)); SGN[(ob, arm, h)] = sg
        say(f"   {arm:5s} {h:3s} {'thick ' if ob == 'X' else 'energy'} old {wo[0]:+.4f} [{wo[1]:+.4f}, {wo[2]:+.4f}] -> new {wn[0]:+.4f} [{wn[1]:+.4f}, {wn[2]:+.4f}]"
            f" | pooled {tf - tn:+.4f} [{lo:+.4f}, {hi:+.4f}] | 5 methods: {sg}")
# h20 interior energy Tg (Phase 28 post hoc / pre-declared interior values) moved by the pooled reference change
dE = POOLB["E"][0] - POOLB["E"][2]
INT = {"rough": -0.0080, "free": -0.0200}
say(f"   h20 interiors (energy, Phase 28 values shifted by the pooled reference change {dE:+.4f}): " +
    ", ".join(f"{a} {v - dE:+.4f}" for a, v in INT.items()))

# ---------------------------------------------------------------- grading
say("\n== Grading ==")
msid_ok = None
if os.path.exists("logs/msid_check.out"):
    t = open("logs/msid_check.out").read()
    try:
        line = [l for l in t.splitlines() if l.startswith("new melts:")][0]
        npass = int(line.split()[2].split("/")[0]); rows = [l.split() for l in t.splitlines() if re.match(r"m\d+ ", l) and len(l.split()) > 5]
        mids = np.array([float(r[2]) for r in rows]); ref = float([l.split() for l in t.splitlines() if l.startswith("phase1")][0][5])
        msid_ok = npass == 16 and np.abs(mids - ref).max() <= 0.13
        say(f"1. equilibration: {npass}/16 pass drift, max |mid-n − ref| {np.abs(mids - ref).max():.3f} (≤ 0.13) -> {'PASS' if msid_ok else 'FAIL'}")
    except Exception as e:
        say(f"1. equilibration: could not parse logs/msid_check.out ({e})")
else:
    say("1. equilibration: run python msid_check.py > logs/msid_check.out first")
g2 = all(abs(BIAS[ob][0]) <= 0.005 and BIAS[ob][1] <= 0 <= BIAS[ob][2] for ob in COLB)
say(f"2. no reference bias: volume {BIAS['X'][0]:+.4f} [{BIAS['X'][1]:+.4f}, {BIAS['X'][2]:+.4f}], energy {BIAS['E'][0]:+.4f} "
    f"[{BIAS['E'][1]:+.4f}, {BIAS['E'][2]:+.4f}] (|.| ≤ 0.005, CI includes 0) -> {'PASS' if g2 else 'FAIL'}")
g3 = all(VAR[ob][1] > 0.05 and VAR[ob][4] <= 1.5 * VAR[ob][5] for ob in COLB)
say(f"3. no extra melt-to-melt variance: volume p {VAR['X'][1]:.3f}, sd ratio {VAR['X'][4]/VAR['X'][5]:.2f}; energy p {VAR['E'][1]:.3f}, "
    f"sd ratio {VAR['E'][4]/VAR['E'][5]:.2f} -> {'PASS' if g3 else 'FAIL'}")
e_ok = all(RE[("E",) + k][1][2] < 0 for k in FARMS)
mv = max(abs(RE[k][1][0] - RE[k][0][0]) for k in RE)
ints = all(v - dE < 0 for v in INT.values())
g4 = e_ok and mv < 0.005 and ints
say(f"4. Phase 28 survives: all energy film − bulk upper bounds < 0: {e_ok}; max per-seed shift change {mv:.4f} (< 0.005); "
    f"interiors stay < 0: {ints} -> {'PASS' if g4 else 'FAIL'}")

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
for i, (ob, lab) in enumerate((("X", "volume Tg"), ("E", "energy Tg"))):
    a = ax[i]; o = old(ob)
    a.axhspan(o.mean() - 1.96 * o.std(ddof=1) / np.sqrt(len(o)), o.mean() + 1.96 * o.std(ddof=1) / np.sqrt(len(o)), color="0.85", label="old reference, 95 % CI of mean")
    a.plot(np.full(len(o), 0) + rng.uniform(-0.25, 0.25, len(o)), o, "o", color="0.45", ms=4, label="old: 18 seeds, one melt")
    for j, m in enumerate(MELTS):
        y = [TGN[(ob, BASE, m, 1)], TGN[(ob, BASE, m, 2)]]
        a.plot([j + 1.5, j + 1.5], y, "-", color="#2a6fb0", lw=1); a.plot([j + 1.5] * 2, y, "o", color="#2a6fb0", ms=4, label="new: 2 seeds per melt" if j == 0 else None)
    mm = melt_means(ob); a.axhline(mm.mean(), color="#2a6fb0", ls="--", lw=1.2, label=f"new mean {mm.mean():.4f}")
    a.set_xticks([0] + [j + 1.5 for j in range(len(MELTS))]); a.set_xticklabels(["old"] + [f"m{m}" for m in MELTS], fontsize=7)
    a.set_ylabel(lab); a.set_title(f"({'ab'[i]}) {lab}: new − old {BIAS[ob][0]:+.4f} [{BIAS[ob][1]:+.4f}, {BIAS[ob][2]:+.4f}]"); a.legend(fontsize=7, loc="upper right")
a = ax[2]; keys = list(FARMS)
for k, (ob, mk) in enumerate((("X", "o"), ("E", "s"))):
    xo = [RE[(ob,) + key][0][0] for key in keys]; xn = [RE[(ob,) + key][1][0] for key in keys]
    lo = [RE[(ob,) + key][1][1] for key in keys]; hi = [RE[(ob,) + key][1][2] for key in keys]
    y = np.arange(len(keys)) + (0.18 if ob == "E" else -0.18)
    a.plot(xo, y, mk, mfc="none", color="0.5", label=f"{'thickness' if ob == 'X' else 'energy'}, old ref")
    a.errorbar(xn, y, xerr=[np.array(xn) - lo, np.array(hi) - xn], fmt=mk, color="#2a6fb0" if ob == "X" else "#c4622d", capsize=2,
               label=f"{'thickness' if ob == 'X' else 'energy'}, new ref (95 %)")
a.axvline(0, color="k", lw=0.8); a.set_yticks(range(len(keys))); a.set_yticklabels([f"{x} {h}" for x, h in keys])
a.set_xlabel("film Tg − bulk Tg (same observable)"); a.set_title("(c) Phase 28 shifts, old vs new bulk reference"); a.legend(fontsize=7, loc="lower left")
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/bulkmelts.png", dpi=130)
with open("logs/bulkmelts_analysis.out", "w") as f: f.write("\n".join(LOG) + "\n")
