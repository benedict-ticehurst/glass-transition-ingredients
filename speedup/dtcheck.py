"""Speed-up step 2: does dt = 0.01 reproduce the dt = 0.005 Tg? (pre-declared in README, "Speed-up checks")
bulk: 16 Phase 29 melts, velocity seed 1, dt 0.01 vs the same melt at dt 0.005 (paired by melt). Energy Tg (PE per bead, col 5) and volume Tg (V, col 4).
film: Phase 31 h6 films on rough eps 1.3, seeds 1-24, dt 0.01 vs dt 0.005 (paired by seed). Energy Tg (PE per polymer bead, col 6).
Tg = baseline hinge T <= 0.8 (Phases 28-42) per run; paired difference, t 95 % CI. Also PE and V at T = 0.3 and 0.8 (report only).
"""
import os, numpy as np
from scipy import stats
os.chdir(os.path.dirname(os.path.abspath(__file__)))
src = open("../phase32-box/box.py").read(); ns = {"np": np, "stats": stats, "rng": np.random.default_rng(42), "NBOOT": 1000}
exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns); hinge = ns["hinge"]
LOG = []
def say(*a): s = " ".join(str(x) for x in a); print(s); LOG.append(s)
def load(p): c = np.loadtxt(p, comments="#", ndmin=2); return c[np.argsort(c[:, 1])]
def at(c, T, col): return np.interp(T, c[:, 1], c[:, col])
def ci(d): h = stats.t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d)); return d.mean(), d.mean() - h, d.mean() + h
def fmt(d): m, lo, hi = ci(d); return f"{m:+.4f} [{lo:+.4f}, {hi:+.4f}] (sd {d.std(ddof=1):.4f}, n {len(d)}, {(d > 0).sum()}/{len(d)} +)"
say("Speed-up step 2: dt 0.01 vs dt 0.005")
SETS = {"bulk": ([(f"../phase29-bulkmelts/data/cool_m{m}_v1.dat", f"data/cool_dt01_m{m}_v1.dat") for m in range(1, 17)], {"E": 5, "V": 4}),
        "film": ([(f"../phase31-strong/data/cool_h6_s{s}_e1.3_r1e-3.dat", f"data/cool_dt01_h6_s{s}_e1.3_r1e-3.dat") for s in range(1, 25)], {"E": 6, "V": 4})}
D = {}
for name, (pairs, cols) in SETS.items():
    pairs = [p for p in pairs if os.path.exists(p[1])]
    say(f"\n-- {name}: {len(pairs)} pairs --")
    for ob, col in cols.items():
        t0 = np.array([hinge(*(lambda c: (c[:, 1], c[:, col]))(load(a))) for a, b in pairs])
        t1 = np.array([hinge(*(lambda c: (c[:, 1], c[:, col]))(load(b))) for a, b in pairs])
        D[(name, ob)] = (t0, t1)
        say(f"   Tg {ob}: dt 0.005 {t0.mean():.4f}, dt 0.01 {t1.mean():.4f}, paired diff {fmt(t1 - t0)}")
        for T in (0.3, 0.8):
            y0 = np.array([at(load(a), T, col) for a, b in pairs]); y1 = np.array([at(load(b), T, col) for a, b in pairs])
            say(f"      {ob} at T {T}: {y0.mean():.4f} -> {y1.mean():.4f} (diff {fmt(y1 - y0)}; rel {(y1 - y0).mean() / abs(y0.mean()):+.2%})")
if all(len(D.get((n, "E"), ([], []))[0]) for n in ("bulk", "film")):
    be = D[("bulk", "E")][1] - D[("bulk", "E")][0]; fe = D[("film", "E")][1] - D[("film", "E")][0]
    sh = fe.mean() - be.mean(); se = np.sqrt(fe.var(ddof=1) / len(fe) + be.var(ddof=1) / len(be))
    say("\n== Grading (pre-declared) ==")
    m, lo, hi = ci(be); say(f"D1. bulk energy Tg change |mean| <= 0.004 and CI inside ±0.008: {fmt(be)} -> {'PASS' if abs(m) <= 0.004 and lo >= -0.008 and hi <= 0.008 else 'FAIL'}")
    m, lo, hi = ci(fe); say(f"D2. film energy Tg change |mean| <= 0.005 and CI inside ±0.010: {fmt(fe)} -> {'PASS' if abs(m) <= 0.005 and lo >= -0.010 and hi <= 0.010 else 'FAIL'}")
    say(f"D3. film − bulk changes by <= 0.005: {sh:+.4f} ± {se:.4f} -> {'PASS' if abs(sh) <= 0.005 else 'FAIL'}")
open("logs/dtcheck.out", "w").write("\n".join(LOG) + "\n")
