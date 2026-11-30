"""Phase 43: rate dependence of film − bulk energy Tg (pre-declared, README Phase 43). All runs dt 0.01 (speedup/ validated).
Films (seeds 1-12): h3 / h4 / h6 on rough eps 1.3, h6 free.  Bulk: Phase 29 melts m1-12.  q = 3e-3, 1e-3, 3e-4, 1e-4.
Tg = baseline hinge (T <= 0.8, Phases 28-42) per run on PE per bead (total; polymer-only pair energy as secondary).
film − bulk at each rate = mean(film) − mean(bulk); slope = least-squares slope of film − bulk vs log10(1/q_eff) (per decade
slower). CIs: bootstrap, seeds resampled once per replicate and kept across rates (paired), melts likewise.
Report only: first-slab (0-1 sigma) bead count per sigma^2 at T 0.47 for the rough films.
Usage: python rate43.py     (SMOKE=1: the q 1e-2 smoke files stand in for every seed and rate)
"""
import os, numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
src = open("../phase32-box/box.py").read(); ns = {"np": np, "stats": stats, "rng": np.random.default_rng(42), "NBOOT": 1000}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns); hinge = ns["hinge"]
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)
RATES = ["3e-3", "1e-3", "3e-4", "1e-4"]; SEEDS = range(1, 13); MELTS = range(1, 13); DT = 0.01
def qeff(q, nev): q = float(q); return 0.8 / (80 * nev * round(0.01 / (q * DT * nev)) * DT)
X = {r: np.log10(1 / qeff(r, 50)) for r in RATES}; XB = {r: np.log10(1 / qeff(r, 10)) for r in RATES}
TYPES = {"h3": ("h3 ε1.3", 6, 7), "h4": ("h4 ε1.3", 6, 7), "h6": ("h6 ε1.3", 6, 7), "free": ("h6 free", 5, 6)}
def fpath(t, s, r):
    if SMOKE: return {"free": "data/cool_smk_free.dat", "bulk": "data/cool_smk_bulk.dat"}.get(t, f"data/cool_smk_{t if t != 'h6' else 'h4'}_e1.3_r1e-2.dat")
    if t == "bulk": return f"data/cool_bulk_m{s}_r{r}.dat"
    if t == "free": return f"data/cool_free_h6_s{s}_r{r}.dat"
    return f"data/cool_{t}_s{s}_e1.3_r{r}.dat"
def load(p): c = np.loadtxt(p, comments="#", ndmin=2); return c[np.argsort(c[:, 1])]
def tg(p, col): c = load(p); return hinge(c[:, 1], c[:, col])
say("Phase 43: rate dependence of film − bulk energy Tg (dt 0.01)" + ("   [SMOKE]" if SMOKE else ""))
say("q_eff (films, nev 50): " + ", ".join(f"{r} -> {qeff(r, 50):.3e}" for r in RATES) + "; bulk (nev 10): " + ", ".join(f"{qeff(r, 10):.3e}" for r in RATES))

# Tg arrays: T[(type, obs)] = array [n_seed, n_rate] (NaN where missing)
T = {}
for t, (lab, ce, cp) in list(TYPES.items()) + [("bulk", ("bulk", 5, 6))]:
    ids = MELTS if t == "bulk" else SEEDS
    for obs, col in (("E", ce), ("P", cp)):
        A = np.full((len(ids), len(RATES)), np.nan)
        for i, s in enumerate(ids):
            for j, r in enumerate(RATES):
                p = fpath(t, s, r)
                if os.path.exists(p): A[i, j] = tg(p, col)
        T[(t, obs)] = A
rng = np.random.default_rng(43); NB = 4000
xf = np.array([X[r] for r in RATES]); xb = np.array([XB[r] for r in RATES])
def slope(x, y): return np.polyfit(x, y, 1)[0]
def analyse(t, obs):
    F, B = T[(t, obs)], T[("bulk", obs)]
    d = np.nanmean(F, 0) - np.nanmean(B, 0)            # film − bulk per rate (rate-matched: bulk q differs from film q by < 1 %)
    sl = slope(xf, d); bs = []; bd = []
    for _ in range(NB):
        i = rng.integers(0, F.shape[0], F.shape[0]); k = rng.integers(0, B.shape[0], B.shape[0])
        db = np.nanmean(F[i], 0) - np.nanmean(B[k], 0); bd.append(db); bs.append(slope(xf, db))
    return d, np.percentile(bd, [2.5, 97.5], axis=0), sl, np.percentile(bs, [2.5, 97.5]), np.array(bs)
for obs, lab in (("E", "total PE per bead"), ("P", "polymer-only pair energy")):
    say(f"\n-- energy Tg by {lab}: mean per rate (n), and film − bulk [95 % bootstrap] --")
    B = T[("bulk", obs)]
    bsl = slope(xb, np.nanmean(B, 0)); bbs = [slope(xb, np.nanmean(B[rng.integers(0, B.shape[0], B.shape[0])], 0)) for _ in range(NB)]
    say("   bulk     : " + "  ".join(f"{r} {np.nanmean(B[:, j]):.4f} ({np.isfinite(B[:, j]).sum()})" for j, r in enumerate(RATES))
        + f" | slope per decade slower {bsl:+.4f} [{np.percentile(bbs, 2.5):+.4f}, {np.percentile(bbs, 97.5):+.4f}]")
    T[("bulkslope", obs)] = (bsl, np.percentile(bbs, [2.5, 97.5]))
    for t, (tl, *_ ) in TYPES.items():
        F = T[(t, obs)]
        if not np.isfinite(F).any(): continue
        d, ci, sl, sci, bs = analyse(t, obs); T[("res", t, obs)] = (d, ci, sl, sci, bs)
        say(f"   {tl:8s} : " + "  ".join(f"{r} {np.nanmean(F[:, j]):.4f} ({np.isfinite(F[:, j]).sum()})" for j, r in enumerate(RATES)))
        say(f"              film − bulk: " + "  ".join(f"{r} {d[j]:+.4f} [{ci[0][j]:+.4f}, {ci[1][j]:+.4f}]" for j, r in enumerate(RATES))
            + f" | slope per decade slower {sl:+.4f} [{sci[0]:+.4f}, {sci[1]:+.4f}]")

say("\n-- report only: first-slab (0-1σ) beads per σ² at T 0.47 --")
N1 = {}
for t in ("h3", "h4", "h6"):
    v = []
    for r in RATES:
        x = []
        for s in SEEDS:
            p = fpath(t, s, r).replace("cool_", "lay_")
            if not os.path.exists(p): continue
            raw = open(p).read().split("\n"); blocks = []; i = 0
            while i < len(raw):
                L = raw[i].split()
                if len(L) == 3 and not raw[i].startswith("#"):
                    n = int(L[1]); rows = np.array([[float(z) for z in raw[i + 1 + k].split()] for k in range(n)]); blocks.append(rows); i += n + 1
                else: i += 1
            Tc = load(fpath(t, s, r))[:, 1]; c = np.loadtxt(fpath(t, s, r), comments="#", ndmin=2)[:, 1]   # same order as blocks
            m = min(len(blocks), len(c)); n1 = np.array([b[0, 1] / 900.0 for b in blocks[:m]])
            o = np.argsort(c[:m]); x.append(np.interp(0.47, c[:m][o], n1[o]))
        v.append(np.mean(x) if x else np.nan)
    N1[t] = v; say(f"   {t}: " + "  ".join(f"{r} {a:.4f}" for r, a in zip(RATES, v)))

def G(ok): return "PASS" if ok else "FAIL"
if not SMOKE and all(("res", t, "E") in T for t in TYPES):
    R = {t: T[("res", t, "E")] for t in TYPES}; bsl, bci = T[("bulkslope", "E")]
    say("\n== Grading (pre-declared, README Phase 43) ==")
    say(f"P1. bulk Tg falls on slower cooling: slope per decade slower in [−0.020, −0.004] and upper bound < 0: {bsl:+.4f} [{bci[0]:+.4f}, {bci[1]:+.4f}] -> {G(-0.020 <= bsl <= -0.004 and bci[1] < 0)}")
    say(f"P2. h3 film − bulk widens on slower cooling: slope lower bound > 0: {R['h3'][2]:+.4f} [{R['h3'][3][0]:+.4f}, {R['h3'][3][1]:+.4f}] -> {G(R['h3'][3][0] > 0)}")
    say(f"P3. h4 the same way but less: 0 < slope(h4) < slope(h3): {R['h4'][2]:+.4f} vs {R['h3'][2]:+.4f} -> {G(0 < R['h4'][2] < R['h3'][2])}")
    dd = R["h3"][4] - R["free"][4]; lo = np.percentile(dd, 2.5)
    say(f"P4. opposite signs: free slope < 0 ({R['free'][2]:+.4f} [{R['free'][3][0]:+.4f}, {R['free'][3][1]:+.4f}]) and h3 − free slope lower bound > 0 ({R['h3'][2] - R['free'][2]:+.4f}, lower {lo:+.4f}) -> {G(R['free'][2] < 0 and lo > 0)}")
    say(f"P5. h6 ε1.3 slope between free and h4: {R['free'][2]:+.4f} < {R['h6'][2]:+.4f} < {R['h4'][2]:+.4f} -> {G(R['free'][2] < R['h6'][2] < R['h4'][2])}")
    j = RATES.index("1e-3"); ref = {"h3": 0.039, "h4": 0.021, "h6": 0.000}
    ok6 = all(abs(R[t][0][j] - v) <= 0.015 for t, v in ref.items())
    say(f"P6. q 1e-3 reproduces Phases 40/31 within ±0.015: " + ", ".join(f"{t} {R[t][0][j]:+.4f} (ref {v:+.3f})" for t, v in ref.items()) + f" -> {G(ok6)}")

fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cols = {"h3": "#08519c", "h4": "#3182bd", "h6": "#9ecae1", "free": "#e6550d"}
B = T[("bulk", "E")]
ax[0].errorbar(xb, np.nanmean(B, 0), yerr=stats.t.ppf(0.975, max(B.shape[0] - 1, 1)) * np.nanstd(B, 0, ddof=1) / np.sqrt(B.shape[0]), fmt="ks-", label="bulk")
for t, (tl, *_ ) in TYPES.items():
    F = T[(t, "E")]; ax[0].errorbar(xf, np.nanmean(F, 0), yerr=stats.t.ppf(0.975, max(F.shape[0] - 1, 1)) * np.nanstd(F, 0, ddof=1) / np.sqrt(F.shape[0]), fmt="o-", color=cols[t], label=tl)
    if ("res", t, "E") in T:
        d, ci, sl, *_ = T[("res", t, "E")]
        ax[1].errorbar(xf, d, yerr=[d - ci[0], ci[1] - d], fmt="o-", color=cols[t], capsize=3, label=f"{tl} ({sl:+.3f}/dec)")
    if ("res", t, "P") in T:
        d, ci, sl, *_ = T[("res", t, "P")]
        ax[2].errorbar(xf, d, yerr=[d - ci[0], ci[1] - d], fmt="o-", color=cols[t], capsize=3, label=f"{tl} ({sl:+.3f}/dec)")
for a in ax: a.set_xlabel("log10(1/q)  (slower →)")
ax[0].set_ylabel("energy Tg"); ax[0].set_title("(a) energy Tg by rate", loc="left", fontsize=9)
ax[1].set_ylabel("film − bulk (total PE)"); ax[1].set_title("(b) film − bulk, total energy; slope per decade slower", loc="left", fontsize=9)
ax[2].set_ylabel("film − bulk (polymer pair energy)"); ax[2].set_title("(c) film − bulk, polymer-only energy", loc="left", fontsize=9)
for a in ax[1:]: a.axhline(0, color="k", lw=0.8)
for a in ax: a.legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig("smoke/rate43_smoke.png" if SMOKE else "figures/rate43.png", dpi=120)
open("smoke/rate43_smoke.out" if SMOKE else "logs/rate43.out", "w").write("\n".join(LOG) + "\n")
