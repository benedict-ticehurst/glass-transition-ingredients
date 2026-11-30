"""Phase 39: annealed adsorption at N = 1000 vs N = 50 (8 films each, 60σ box, h6 build, rough ε 0.78).
Measures (pre-declared, README Phase 39):
  n1 = first-layer beads per σ² (z < 1.35) at T = 0.47 on the reheat (_h, "before") and recool (_c, "after") legs of the
       0.2 -> 0.80 -> 0.2 cycle (Phases 15/19 definition), for the annealed glass and the plain reference glass of the
       same film. Excess = ann − ref per film; survival = mean excess after / mean excess before.
  growth during the anneal (data/anneal_*.dat, n1 vs time at 0.52).
  residence after 10^4 τ at 0.52 (first-layer dumps): fraction of the first frame's beads / chains still in the layer.
  energy Tg (PE per bead, baseline hinge T <= 0.8, Phases 28-38 fit) on the cycle's recool leg, ann − ref per film.
Usage: python anneal39.py      (SMOKE=1: mechanics on the smoke run; the same file stands in for every film and arm)
"""
import os, glob
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
SMOKE = os.environ.get("SMOKE") == "1"
src = open("../phase32-box/box.py").read()
ns = {"np": np, "stats": stats, "rng": np.random.default_rng(39), "NBOOT": 1000}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
hinge = ns["hinge"]
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)
NS_ = (1000, 50); SEEDS = range(1, 9)
DD = "smoke" if SMOKE else "data"
def f_cyc(N, s, arm): return f"data/cool_cyc_smk_{{}}.dat" if SMOKE else f"data/cool_cyc_N{N}_s{s}_{arm}_{{}}.dat"
def f_ann(N, s): return "data/anneal_smk_e0.78_a0.52_t50.dat" if SMOKE else f"data/anneal_N{N}_s{s}_e0.78_a0.52_t10000.dat"
def f_dump(N, s): return "dumps/lay_smk_e0.78_a0.52_t50.lammpstrj" if SMOKE else f"dumps/lay_N{N}_s{s}_e0.78_a0.52_t10000.lammpstrj"
def at(path, T, col):
    c = np.loadtxt(path, comments="#", ndmin=2); o = np.argsort(c[:, 1]); return np.interp(T, c[o, 1], c[o, col])
def frames(path):
    with open(path) as f:
        while True:
            l = f.readline()
            if not l: return
            if l.startswith("ITEM: TIMESTEP"):
                st = int(f.readline()); f.readline(); n = int(f.readline())
                for _ in range(5): f.readline()
                yield st, np.array([f.readline().split() for _ in range(n)], float).reshape(n, -1)
say("Phase 39: annealed adsorption, N = 1000 vs N = 50 (rough ε 0.78, 60σ box)" + ("   [SMOKE]" if SMOKE else ""))

R = {}
for N in NS_:
    for s in SEEDS:
        fa, fr = f_cyc(N, s, "ann"), f_cyc(N, s, "ref")
        if not all(os.path.exists(x.format(p)) for x in (fa, fr) for p in "hc"): continue
        r = {"b_ann": at(fa.format("h"), 0.47, 6), "a_ann": at(fa.format("c"), 0.47, 6),
             "b_ref": at(fr.format("h"), 0.47, 6), "a_ref": at(fr.format("c"), 0.47, 6)}
        for arm, f in (("ann", fa), ("ref", fr)):
            c = np.loadtxt(f.format("c"), comments="#", ndmin=2); r[f"tg_{arm}"] = hinge(c[:, 1], c[:, 7])
        if os.path.exists(f_ann(N, s)):
            a = np.loadtxt(f_ann(N, s), comments="#", ndmin=2); r["trace"] = a
        if os.path.exists(f_dump(N, s)):
            fr_ = [(st, set(d[:, 0].astype(int)), set(d[:, 1].astype(int))) for st, d in frames(f_dump(N, s))]
            s0, b0, c0 = fr_[0]
            r["res"] = np.array([[(st - s0) * 0.005, len(b & b0) / len(b0), len(c & c0) / len(c0)] for st, b, c in fr_])
        R[(N, s)] = r
for N in NS_: say(f"N = {N}: {sum(1 for k in R if k[0] == N)}/8 films with both arms cycled")

def arr(N, k): return np.array([R[(N, s)][k] for s in SEEDS if (N, s) in R])
def ms(x): return f"{x.mean():+.4f} ± {x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan:.4f} ({(x > 0).sum()}/{len(x)} +)"
say("\n-- first-layer beads per σ² at T = 0.47 (reheat leg = before, recool leg = after the 0.80 cycle) --")
EXC = {}
for N in NS_:
    if not arr(N, "b_ann").size: continue
    eb, ea = arr(N, "b_ann") - arr(N, "b_ref"), arr(N, "a_ann") - arr(N, "a_ref")
    EXC[N] = (eb, ea)
    say(f"   N {N:4d}: ref before {arr(N, 'b_ref').mean():.4f}, ann before {arr(N, 'b_ann').mean():.4f} | excess before {ms(eb)}   after {ms(ea)}   "
        f"kept {ea.mean() / eb.mean():.0%}" if eb.mean() != 0 else f"   N {N}: excess before 0 (smoke)")
say("\n-- growth during the anneal at 0.52 (n1 at start / after 2000τ / end) --")
for N in NS_:
    tr = [R[(N, s)]["trace"] for s in SEEDS if (N, s) in R and "trace" in R[(N, s)]]
    if tr:
        t0 = [t[0, 0] for t in tr]
        def nat(t, dtau): return np.interp(t[0, 0] + dtau / 0.005, t[:, 0], t[:, 3])
        T_end = min((t[-1, 0] - t[0, 0]) * 0.005 for t in tr)
        say(f"   N {N:4d}: {np.mean([t[0, 3] for t in tr]):.4f} / {np.mean([nat(t, min(2000, T_end)) for t in tr]):.4f} / {np.mean([t[-1, 3] for t in tr]):.4f}  ({T_end:.0f}τ)")
say("\n-- residence in the first layer at the end of the anneal (fraction of the first frame's beads / chains) --")
RS = {}
for N in NS_:
    rs = [R[(N, s)]["res"][-1] for s in SEEDS if (N, s) in R and "res" in R[(N, s)]]
    if rs:
        rs = np.array(rs); RS[N] = rs
        say(f"   N {N:4d}: after {rs[0, 0]:.0f}τ beads {rs[:, 1].mean():.3f} ± {rs[:, 1].std(ddof=1) / np.sqrt(len(rs)) if len(rs) > 1 else 0:.3f}, "
            f"chains {rs[:, 2].mean():.3f}")
say("\n-- energy Tg on the recool leg (baseline hinge), ann − ref per film --")
TG = {}
for N in NS_:
    if not arr(N, "tg_ann").size: continue
    d = arr(N, "tg_ann") - arr(N, "tg_ref"); TG[N] = d
    say(f"   N {N:4d}: ref {arr(N, 'tg_ref').mean():.4f}, ann {arr(N, 'tg_ann').mean():.4f}, ann − ref {ms(d)}")

if not SMOKE and all(N in EXC for N in NS_):
    say("\n== Grading (pre-declared, README Phase 39) ==")
    ok1 = all(EXC[N][0].mean() >= 0.015 and (EXC[N][0] > 0).sum() >= 7 for N in NS_)
    say(f"P1. annealing grows the layer at both N (excess before ≥ +0.015, ≥ 7/8 +): " + "; ".join(f"N {N} {ms(EXC[N][0])}" for N in NS_) + f" -> {'PASS' if ok1 else 'FAIL'}")
    eb, ea = EXC[1000]; k = ea.mean() / eb.mean()
    say(f"P2. main hypothesis, N = 1000: ≥ 30 % of the excess survives the 0.80 cycle, ≥ 6/8 + after: kept {k:.0%}, after {ms(ea)} -> "
        f"{'PASS' if k >= 0.30 and (ea > 0).sum() >= 6 else 'FAIL'}")
    eb, ea = EXC[50]; k = ea.mean() / eb.mean()
    say(f"P3. N = 50 control: < 30 % survives: kept {k:.0%} -> {'PASS' if k < 0.30 else 'FAIL'}")
    ok4 = all(N in TG and abs(TG[N].mean()) <= 0.010 for N in NS_)
    say(f"P4. no lasting Tg effect (recool energy Tg ann − ref within ±0.010): " + "; ".join(f"N {N} {ms(TG[N])}" for N in NS_ if N in TG) + f" -> {'PASS' if ok4 else 'FAIL'}")
    if all(N in RS for N in NS_):
        c1, b1, b0 = RS[1000][:, 2].mean(), RS[1000][:, 1].mean(), RS[50][:, 1].mean()
        say(f"P5. residence: chains N1000 {c1:.3f} (≥ 0.99), beads N1000 {b1:.3f} vs N50 {b0:.3f} (within ±0.05) -> {'PASS' if c1 >= 0.99 and abs(b1 - b0) <= 0.05 else 'FAIL'}")

fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
cs = {1000: "#c4622d", 50: "#2a6fb0"}
for N in NS_:
    if N in EXC:
        eb, ea = EXC[N]
        for i, (lab, v) in enumerate((("before", eb), ("after", ea))):
            x = i + (0.12 if N == 1000 else -0.12)
            ax[0].plot(np.full(len(v), x), v, "o", color=cs[N], mfc=cs[N] if N == 1000 else "white", alpha=0.8, label=f"N = {N}" if i == 0 else None)
            ax[0].errorbar(x + 0.06, v.mean(), yerr=stats.t.ppf(0.975, max(len(v) - 1, 1)) * v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0, fmt="_", color="k", ms=12, capsize=3)
    for s in SEEDS:
        if (N, s) in R and "trace" in R[(N, s)]:
            t = R[(N, s)]["trace"]; ax[1].plot((t[:, 0] - t[0, 0]) * 0.005, t[:, 3], color=cs[N], lw=0.8, alpha=0.7, label=f"N = {N}" if s == 1 else None)
        if (N, s) in R and "res" in R[(N, s)]:
            r = R[(N, s)]["res"]; ax[2].plot(r[:, 0], r[:, 1], color=cs[N], lw=0.8, alpha=0.7, label=f"N = {N} beads" if s == 1 else None)
            ax[2].plot(r[:, 0], r[:, 2], color=cs[N], lw=0.8, ls=":", alpha=0.7, label=f"N = {N} chains" if s == 1 else None)
ax[0].axhline(0, color="k", lw=0.8); ax[0].set_xticks([0, 1], ["before the 0.80 cycle", "after"]); ax[0].set_ylabel("excess first-layer beads per σ² at 0.47 (ann − ref)")
ax[0].set_title("(a) annealed excess and its survival", loc="left", fontsize=9); ax[0].legend(fontsize=7, frameon=False)
ax[1].set_xlabel("anneal time at T = 0.52 (τ)"); ax[1].set_ylabel("first-layer beads per σ²"); ax[1].set_title("(b) layer growth during the anneal", loc="left", fontsize=9); ax[1].legend(fontsize=7, frameon=False)
ax[2].set_xlabel("anneal time (τ)"); ax[2].set_ylabel("fraction still in the first layer"); ax[2].set_title("(c) residence (solid beads, dotted chains)", loc="left", fontsize=9); ax[2].legend(fontsize=7, frameon=False)
fig.tight_layout(); fig.savefig("smoke/anneal39_smoke.png" if SMOKE else "figures/anneal39.png", dpi=120)
open("smoke/anneal39_smoke.out" if SMOKE else "logs/anneal39.out", "w").write("\n".join(LOG) + "\n")
