"""Phase 21: h = 6 film Tg with 30 seeds per system, graded against the README predictions.

Systems: free-standing, plain rough eps 0.78, sites eps 3.0 / 6.0 (Phase 20 substrate). Bulk: fixed-area, 18 seeds.
Seeds 1-6: free ../phase03-films, plain ../phase08-rough (1-3) and ../phase17-thin (4-6), sites ../phase20-sites, bulk ../phase03-films.
Seeds 7-30 (bulk 7-18): ./data.
Primary: per-seed hinge Tg (grid 0.25-0.75, T <= 0.8), mean ± sem, 95 % t-interval; paired differences by seed.
Secondary: pooled-curve fit (each seed's h(T) normalised at T = 0.79, averaged, one hinge), 95 % bootstrap interval over seeds.
Usage: python thin_stats.py
"""
import os

import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

os.chdir(os.path.dirname(os.path.abspath(__file__)))
TB_GRID = np.linspace(0.25, 0.75, 501)
TC = np.round(np.arange(0.21, 0.80, 0.01), 3)
SEEDS = range(1, 31)
SYS = ["free", "0.78", "3.0", "6.0"]
LAB = {"free": "free-standing", "0.78": "plain rough ε 0.78", "3.0": "sites ε 3", "6.0": "sites ε 6"}
NBOOT = 1000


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
        return f"../phase03-films/data/cool_bulkuni_s{s}.dat" if s <= 6 else f"data/cool_bulkuni_s{s}.dat"
    if x == "free":
        return f"../phase03-films/data/cool_h6_s{s}.dat" if s <= 6 else f"data/cool_h6_s{s}.dat"
    if x == "0.78":
        return (f"../phase08-rough/data/cool_h6_s{s}_e0.78_r1e-3.dat" if s <= 3 else f"../phase17-thin/data/cool_h6_s{s}_e0.78_r1e-3.dat"
                if s <= 6 else f"data/cool_h6_s{s}_e0.78_r1e-3.dat")
    return (f"../phase20-sites/data/cool_site_h6_s{s}_es{x}_r1e-3.dat" if s <= 6 else f"data/cool_site_h6_s{s}_es{x}_r1e-3.dat")


def done(p):
    g = p.replace("/cool_", "/glass_").replace(".dat", ".data")
    return os.path.exists(p) and os.path.exists(g)


def load(p):
    d = np.loadtxt(p, comments="#", ndmin=2)
    sel = d[:, 1] <= 0.8
    o = np.argsort(d[:, 1])
    return hinge(d[sel, 1], d[sel, 2]), np.interp(TC, d[o, 1], d[o, 2])


TG, CUR = {}, {}
for x in ["bulk"] + SYS:
    for s in (range(1, 19) if x == "bulk" else SEEDS):
        p = path(x, s)
        if done(p):
            TG[(x, s)], c = load(p)
            CUR[(x, s)] = c / c[-1]
print("runs: " + "  ".join(f"{x} {sum(1 for k in TG if k[0] == x)}" for x in ["bulk"] + SYS))


def ci(v):
    v = np.asarray(v, float); n = len(v)
    m, se = v.mean(), v.std(ddof=1) / np.sqrt(n)
    h = stats.t.ppf(0.975, n - 1) * se
    return m, se, m - h, m + h


def seeds_of(x):
    return [s for s in (range(1, 19) if x == "bulk" else SEEDS) if (x, s) in TG]


rng = np.random.default_rng(21)
GRID_B = np.linspace(0.30, 0.70, 201)


def pooled(x, boot=NBOOT):
    S = seeds_of(x); C = np.array([CUR[(x, s)] for s in S])
    tg = hinge(TC, C.mean(0), GRID_B)
    bs = np.array([hinge(TC, C[rng.integers(0, len(S), len(S))].mean(0), GRID_B) for _ in range(boot)])
    return tg, bs


tb = np.array([TG[("bulk", s)] for s in seeds_of("bulk")])
TB = ci(tb)
print(f"\nBulk (fixed area): {TB[0]:.4f} ± {TB[1]:.4f} (n = {len(tb)}), 95 % [{TB[2]:.4f}, {TB[3]:.4f}]")
print("\n1. Per-seed fits: film Tg − bulk mean (sem added in quadrature for the bulk), 95 % interval")
RES = {}
for x in SYS:
    v = np.array([TG[(x, s)] for s in seeds_of(x)])
    m, se = v.mean() - TB[0], np.hypot(v.std(ddof=1) / np.sqrt(len(v)), TB[1])
    dfree = len(v) + len(tb) - 2
    h = stats.t.ppf(0.975, dfree) * se
    RES[x] = (m, se, m - h, m + h, len(v), v.std(ddof=1))
    print(f"  {LAB[x]:>20}: {m:+.4f} ± {se:.4f}  95 % [{m - h:+.4f}, {m + h:+.4f}]  (n = {len(v)}, per-seed sd {v.std(ddof=1):.3f})")

print(f"\n2. Pooled-curve fit, bootstrap over seeds ({NBOOT}×), film − bulk:")
tbp, tbb = pooled("bulk")
POOL = {}
for x in SYS:
    t, b = pooled(x)
    d = b - tbb
    POOL[x] = (t - tbp, np.percentile(d, 2.5), np.percentile(d, 97.5), d.std())
    print(f"  {LAB[x]:>20}: {t - tbp:+.4f}  95 % [{POOL[x][1]:+.4f}, {POOL[x][2]:+.4f}]  (bootstrap sd {d.std():.4f})")
print(f"  (pooled bulk {tbp:.4f})")

print("\n3. Paired by seed (same film), per-seed fits:")
PAIR = {}
for a, b in (("6.0", "0.78"), ("3.0", "0.78"), ("6.0", "3.0"), ("0.78", "free")):
    d = np.array([TG[(a, s)] - TG[(b, s)] for s in SEEDS if (a, s) in TG and (b, s) in TG])
    PAIR[(a, b)] = ci(d) + (len(d), int(np.sum(d > 0)))
    m, se, lo, hi, n, npos = PAIR[(a, b)]
    print(f"  {LAB[a]} − {LAB[b]}: {m:+.4f} ± {se:.4f}  95 % [{lo:+.4f}, {hi:+.4f}]  ({npos}/{n} > 0)")

print("\n4. First 6 seeds vs new 24 (per-seed means, film − bulk):")
for x in SYS:
    a = [TG[(x, s)] for s in range(1, 7) if (x, s) in TG]; b = [TG[(x, s)] for s in range(7, 31) if (x, s) in TG]
    if a and b:
        print(f"  {LAB[x]:>20}: seeds 1-6 {np.mean(a) - TB[0]:+.4f}   seeds 7-30 {np.mean(b) - TB[0]:+.4f}")

with open("thin_stats_summary.csv", "w") as f:
    f.write("system,method,film_minus_bulk,sem_or_sd,lo95,hi95,n\n")
    for x in SYS:
        m, se, lo, hi, n, _ = RES[x]
        f.write(f"{x},per_seed,{m:.4f},{se:.4f},{lo:.4f},{hi:.4f},{n}\n")
        t, lo, hi, sd = POOL[x]
        f.write(f"{x},pooled,{t:.4f},{sd:.4f},{lo:.4f},{hi:.4f},{n}\n")
    for (a, b), (m, se, lo, hi, n, npos) in PAIR.items():
        f.write(f"{a}-{b},paired,{m:.4f},{se:.4f},{lo:.4f},{hi:.4f},{n}\n")
    f.write(f"bulk,per_seed,{TB[0]:.4f},{TB[1]:.4f},{TB[2]:.4f},{TB[3]:.4f},{len(tb)}\n")

print("\nGrading (README, Phase 21):")
if all(RES[x][4] >= 25 for x in SYS) and len(tb) >= 15:
    m, lo, hi = RES["6.0"][0], RES["6.0"][2], RES["6.0"][3]
    pm, plo, phi = POOL["6.0"][0], POOL["6.0"][1], POOL["6.0"][2]
    ok1 = abs(m) < 0.01 and abs(pm) < 0.01 and lo <= 0 <= hi and plo <= 0 <= phi
    print(f"  1. sites ε 6 − bulk: per-seed {m:+.4f} [{lo:+.4f}, {hi:+.4f}], pooled {pm:+.4f} [{plo:+.4f}, {phi:+.4f}] -> " + ("PASS" if ok1 else "FAIL"))
    above = [x for x in SYS if RES[x][2] > 0 and POOL[x][1] > 0]
    print(f"     'above bulk' by the pre-declared rule (both lower bounds > 0): {', '.join(LAB[x] for x in above) or 'none'}")
    m, se, lo, hi, n, npos = PAIR[("6.0", "0.78")]
    print(f"  2. sites ε 6 − plain: {m:+.4f} [{lo:+.4f}, {hi:+.4f}] -> " + ("PASS" if lo > 0 else "FAIL"))
    m = PAIR[("6.0", "3.0")][0]
    print(f"  3. sites ε 6 − ε 3: {m:+.4f} -> " + ("PASS" if abs(m) < 0.01 else "FAIL"))
    f, p = RES["free"][0], RES["0.78"][0]
    print(f"  4. free {f:+.4f} (Phase 17 −0.053), plain {p:+.4f} (−0.014) -> " + ("PASS" if abs(f + 0.053) < 0.01 and abs(p + 0.014) < 0.01 else "FAIL"))
    print(f"  5. bulk {TB[0]:.4f} (0.466) -> " + ("PASS" if abs(TB[0] - 0.466) < 0.005 else "FAIL"))

# ---- figure ----
C = {"free": "#2a78d6", "0.78": "#eda100", "3.0": "#e87ba4", "6.0": "#008300"}
INK, INK2 = "#1f1f1e", "#5f5e58"
fig, ax = plt.subplots(1, 2, figsize=(12, 4.4))
for i, x in enumerate(SYS):
    v = np.array([TG[(x, s)] for s in seeds_of(x)]) - TB[0]
    ax[0].plot(i + rng.uniform(-0.15, 0.15, len(v)), v, "o", color=C[x], alpha=0.45, ms=5, mec="none")
    m, se, lo, hi = RES[x][:4]
    ax[0].errorbar(i - 0.3, m, yerr=[[m - lo], [hi - m]], fmt="o", color=INK, capsize=4, label="per-seed mean, 95 %" if i == 0 else None)
    t, plo, phi, _ = POOL[x]
    ax[0].errorbar(i + 0.3, t, yerr=[[t - plo], [phi - t]], fmt="s", color=INK2, mfc="white", capsize=4, label="pooled curve, 95 %" if i == 0 else None)
ax[0].axhline(0, color=INK2, lw=1); ax[0].axhspan(TB[2] - TB[0], TB[3] - TB[0], color="#9a9890", alpha=0.18, lw=0)
ax[0].set_xticks(range(4), [LAB[x] for x in SYS]); ax[0].set_ylabel("film Tg − bulk Tg (h = 6, ≈ 5σ)")
ax[0].set_title("30 seeds per system (dots: single films)", loc="left"); ax[0].legend(fontsize=8, frameon=False, loc="lower right")
for x in SYS:
    S = seeds_of(x); C_ = np.array([CUR[(x, s)] for s in S]).mean(0)
    ax[1].plot(TC, C_, "-", color=C[x], label=LAB[x])
Cb = np.array([CUR[("bulk", s)] for s in seeds_of("bulk")]).mean(0)
ax[1].plot(TC, Cb, "--", color=INK, label="bulk (Lz)")
ax[1].axvline(TB[0], color=INK2, lw=0.8, ls=":")
ax[1].set_xlabel("T"); ax[1].set_ylabel("thickness / thickness at T = 0.79 (seed mean)")
ax[1].set_title("pooled cooling curves", loc="left"); ax[1].legend(fontsize=8, frameon=False)
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/thin_stats.png", dpi=200)
print("\nSaved figures/thin_stats.png and thin_stats_summary.csv")
