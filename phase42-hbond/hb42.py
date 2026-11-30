"""Phase 42 (Track C): reversible single site-bead bonds, annealing excess and its survival vs bond kinetics.
Measures (pre-declared, README Phase 42), per arm, ann − ref per seed (paired):
  bonds  = site-bead bonds per σ² (ng / A) at T = 0.47 on the reheat (_h, "before") and recool (_c, "after") legs
  n1     = first-layer beads per σ² (z < 1.35) at 0.47, same legs (Phases 15/19/39 definition)
  kept   = mean excess after / mean excess before
  Tg     = energy Tg (PE per bead, baseline hinge T <= 0.8, Phases 28-41 fit) on the recool leg
Model: kinetics42.py (first-order bond kinetics, rates from the smoke calibration).
Usage: python hb42.py      (SMOKE=1: mechanics on the smoke run; the same file stands in for every arm, seed and leg)
"""
import os
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
from kinetics42 import run as kmodel
SMOKE = os.environ.get("SMOKE") == "1"
src = open("../phase32-box/box.py").read()
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(42), "NBOOT": 1000}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
hinge = ns["hinge"]
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
ARMS = [("lj", 0.0, 1e-4), ("k1t1600", 1.7e-4, 1.7e-4), ("k1t5400", 5e-5, 5e-5), ("k1t21600", 1.25e-5, 1.25e-5),
        ("k5t5400", 2.5e-4, 5e-5), ("k5t21600", 6.25e-5, 1.25e-5)]
SEEDS = range(1, 9)
def f(arm, s, v, leg): return f"data/cool_smk_{leg}.dat" if SMOKE else f"data/cool_{arm}_s{s}_{v}_{leg}.dat"
def at(path, T, col):
    c = np.loadtxt(path, comments="#", ndmin=2); o = np.argsort(c[:, 1]); return np.interp(T, c[o, 1], c[o, col])
say("Phase 42: reversible single site-bead bonds, annealing excess and survival (h6, rough ε 0.78, 256 sites)" + ("   [SMOKE]" if SMOKE else ""))

R = {}
for arm, pon, poff in ARMS:
    for s in SEEDS:
        if not all(os.path.exists(f(arm, s, v, l)) for v in ("ann", "ref") for l in "hc"): continue
        r = {}
        for v in ("ann", "ref"):
            for leg, key in (("h", "b"), ("c", "a")):
                p = f(arm, s, v, leg); A = at(p, 0.47, 3)
                r[f"n1_{key}_{v}"] = at(p, 0.47, 6); r[f"bd_{key}_{v}"] = at(p, 0.47, 10) / A
            c = np.loadtxt(f(arm, s, v, "c"), comments="#", ndmin=2); r[f"tg_{v}"] = hinge(c[:, 1], c[:, 7])
        R[(arm, s)] = r
def arr(arm, k): return np.array([R[(arm, s)][k] for s in SEEDS if (arm, s) in R])
def ms(x): return f"{x.mean():+.4f} ± {x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan:.4f} ({(x > 0).sum()}/{len(x)} +)"
def kept(eb, ea): return ea.mean() / eb.mean() if abs(eb.mean()) > 1e-9 else np.nan
def kept_ci(eb, ea, nb=2000, rg=np.random.default_rng(7)):
    n = len(eb); i = rg.integers(0, n, (nb, n)); k = ea[i].mean(1) / eb[i].mean(1); return np.percentile(k, [2.5, 97.5])

say("\n-- model (kinetics42.py): bound fraction ref / ann before, bond excess per σ² before / after, kept --")
MOD = {}
for arm, pon, poff in ARMS:
    if pon == 0: MOD[arm] = (0.0, 0.0, np.nan); continue
    a, r = kmodel(pon, poff, 4000), kmodel(pon, poff, 0)
    eb, ea = (a["h"] - r["h"]) * 256 / 900.0, (a["c"] - r["c"]) * 256 / 900.0
    MOD[arm] = (eb, ea, ea / eb if eb > 1e-5 else np.nan)
    say(f"   {arm:9s}: {r['h']:.2f} / {a['h']:.2f}   {eb:+.4f} / {ea:+.4f}   kept {MOD[arm][2]:.0%}")

OUT = {}
for obs, lab in (("bd", "site-bead bonds per σ² at 0.47"), ("n1", "first-layer beads per σ² at 0.47")):
    say(f"\n-- {lab}: ref before, excess (ann − ref) before / after the 0.80 cycle, kept [95 % bootstrap] --")
    for arm, *_ in ARMS:
        if not arr(arm, f"{obs}_b_ann").size: continue
        eb = arr(arm, f"{obs}_b_ann") - arr(arm, f"{obs}_b_ref"); ea = arr(arm, f"{obs}_a_ann") - arr(arm, f"{obs}_a_ref")
        k = kept(eb, ea); ci = kept_ci(eb, ea) if len(eb) > 2 and abs(eb.mean()) > 1e-9 else (np.nan, np.nan)
        OUT[(obs, arm)] = (eb, ea, k, ci)
        say(f"   {arm:9s} n {len(eb)}: ref {arr(arm, f'{obs}_b_ref').mean():.4f} | before {ms(eb)} | after {ms(ea)} | kept {k:.0%} [{ci[0]:.0%}, {ci[1]:.0%}]")
say("\n-- energy Tg on the recool leg (baseline hinge), ann − ref per seed --")
TG = {}
for arm, *_ in ARMS:
    if not arr(arm, "tg_ann").size: continue
    d = arr(arm, "tg_ann") - arr(arm, "tg_ref"); TG[arm] = d
    say(f"   {arm:9s}: ref {arr(arm, 'tg_ref').mean():.4f}, ann − ref {ms(d)}")

def G(ok): return "PASS" if ok else "FAIL"
if not SMOKE and len(OUT) == 2 * len(ARMS):
    say("\n== Grading (pre-declared, README Phase 42) ==")
    eb, ea, k, _ = OUT[("n1", "lj")]
    say(f"P1. LJ control: n1 excess before > 0 with ≥ 6/8 +, and kept < 30 %: before {ms(eb)}, kept {k:.0%} -> {G(eb.mean() > 0 and (eb > 0).sum() >= 6 and k < 0.30)}")
    bad = []
    for arm, *_ in ARMS[1:]:
        eb, ea, k, _ = OUT[("bd", arm)]; mb, ma, mk = MOD[arm]
        okb = abs(eb.mean() - mb) <= 0.02; okk = (np.isnan(mk) or mb < 0.01) or abs(k - mk) <= 0.20
        say(f"    {arm:9s}: bond excess before {eb.mean():+.4f} vs model {mb:+.4f} ({'ok' if okb else 'off'}); kept {k:.0%} vs model {mk:.0%} ({'ok' if okk else 'off'})")
        if not (okb and okk): bad.append(arm)
    say(f"P2. bond kinetics follow the first-order model (excess before within ±0.02 per σ², kept within ±20 points where the model excess ≥ 0.01): off in {bad or 'none'} -> {G(not bad)}")
    d = OUT[("bd", "k1t5400")][1] - OUT[("bd", "k5t5400")][1]
    say(f"P3. lifetime alone does not decide: at 5400τ the bond excess left after the cycle is ≥ 0.02 per σ² larger at K1 than at K5 (paired by seed; model {MOD['k1t5400'][1] - MOD['k5t5400'][1]:+.4f}): {ms(d)} -> {G(d.mean() >= 0.02)}")
    ka, kb = OUT[("bd", "k1t5400")][2], OUT[("bd", "k5t21600")][2]
    say(f"P4. collapse on 1/(k_on + k_off): K1 5400τ and K5 21600τ keep within ±15 points: {ka:.0%} vs {kb:.0%} -> {G(abs(ka - kb) <= 0.15)}")
    hi, lo = ("k1t5400", "k1t21600", "k5t21600"), ("lj", "k1t1600", "k5t5400")
    khi = {a: OUT[("n1", a)][2] for a in hi}; klo = {a: OUT[("n1", a)][2] for a in lo}
    ok5 = all(v >= 0.30 for v in khi.values()) and all((v < 0.30) or (abs(OUT[("n1", a)][0].mean()) < 0.005) for a, v in klo.items())
    say(f"P5. beads follow bonds: n1 kept ≥ 30 % where the model keeps ≥ 60 % of bonds {', '.join(f'{a} {v:.0%}' for a, v in khi.items())}; "
        f"< 30 % (or no excess) elsewhere {', '.join(f'{a} {v:.0%}' for a, v in klo.items())} -> {G(ok5)}")
    ok6 = all(abs(TG[a].mean()) <= 0.010 for a in TG)
    say(f"P6. no lasting Tg effect: recool energy Tg ann − ref within ±0.010 in every arm: " + "; ".join(f"{a} {TG[a].mean():+.4f}" for a in TG) + f" -> {G(ok6)}")

fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
cols = {"lj": "#777777", "k1t1600": "#9ecae1", "k1t5400": "#3182bd", "k1t21600": "#08519c", "k5t5400": "#fdae6b", "k5t21600": "#e6550d"}
for j, obs in enumerate(("bd", "n1")):
    for i, (arm, *_ ) in enumerate(ARMS):
        if ("bd", arm) not in OUT: continue
        eb, ea, k, _ = OUT[(obs, arm)]
        for x0, v in ((i - 0.15, eb), (i + 0.15, ea)):
            ax[j].plot(np.full(len(v), x0), v, "o", ms=4, color=cols[arm], mfc=cols[arm] if x0 < i else "white", alpha=0.8)
            ax[j].errorbar(x0 + 0.07, v.mean(), yerr=stats.t.ppf(0.975, max(len(v) - 1, 1)) * v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0, fmt="_", color="k", ms=10, capsize=3)
        if obs == "bd" and arm != "lj":
            ax[j].plot([i - 0.15, i + 0.15], MOD[arm][:2], "kx", ms=7, label="model" if i == 1 else None)
    ax[j].axhline(0, color="k", lw=0.8); ax[j].set_xticks(range(len(ARMS)), [a for a, *_ in ARMS], fontsize=8)
ax[0].set_ylabel("excess site-bead bonds per σ² at 0.47 (ann − ref)"); ax[0].set_title("(a) bond excess: filled before, open after the 0.80 cycle; × model", loc="left", fontsize=9)
ax[0].legend(fontsize=7, frameon=False)
ax[1].set_ylabel("excess first-layer beads per σ² at 0.47"); ax[1].set_title("(b) first-layer bead excess, before / after", loc="left", fontsize=9)
for arm, *_ in ARMS:
    if ("bd", arm) in OUT and arm in TG:
        ax[2].errorbar(TG[arm].mean(), OUT[("n1", arm)][1].mean(), xerr=stats.t.ppf(0.975, max(len(TG[arm]) - 1, 1)) * TG[arm].std(ddof=1) / np.sqrt(len(TG[arm])) if len(TG[arm]) > 1 else 0,
                       fmt="o", color=cols[arm], label=arm)
ax[2].axvline(0, color="k", lw=0.8); ax[2].axvspan(-0.01, 0.01, color="0.9")
ax[2].set_xlabel("recool energy Tg, ann − ref"); ax[2].set_ylabel("n1 excess after the cycle (per σ²)")
ax[2].set_title("(c) does a kept excess move Tg? (grey: ±0.010)", loc="left", fontsize=9); ax[2].legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig("smoke/hb42_smoke.png" if SMOKE else "figures/hb42.png", dpi=120)
open("smoke/hb42_smoke.out" if SMOKE else "logs/hb42.out", "w").write("\n".join(LOG) + "\n")
