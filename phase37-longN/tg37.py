"""Phase 37: fixed-area bulk Tg of the N = 1000 melts vs Phase 29's 16 independent N = 50 melts.
Same input (in.bulk_uniaxial, q = 1e-3), same fits as phase29-bulkmelts/bulkmelts.py (hinge T ≤ 0.8 + 4 alternative
methods; pooled-curve hinge with bootstrap). Columns: 2 = Lz (volume at fixed area), 5 = PE per bead.
Usage: python tg37.py      (STANDIN=1: uses Phase 29 melts 1–4 as stand-in "N = 1000" runs, mechanics only)
"""
import os
import numpy as np
from scipy import stats

os.chdir(os.path.dirname(os.path.abspath(__file__)))
STANDIN = os.environ.get("STANDIN") == "1"
P29 = "../phase29-bulkmelts"
src = open(f"{P29}/bulkmelts.py").read()
ns = {"np": np, "stats": stats}; exec(src[src.index("TC = np.round"):src.index("# ---------------------------------------------------------------- data")], ns)
TC, hinge_pooled, curve, METHODS, BASE, welch, pci = (ns[k] for k in ("TC", "hinge_pooled", "curve", "METHODS", "BASE", "welch", "pci"))
COL = {"X": 2, "E": 5}; NAME = {"X": "volume", "E": "energy"}
rng = np.random.default_rng(37); NB = 1000
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)

REF = {(m, v): np.loadtxt(f"{P29}/data/cool_m{m}_v{v}.dat", ndmin=2) for m in range(1, 17) for v in (1, 2)}
if STANDIN:
    NEW = {(m, v): REF[(m, v)] for m in range(1, 5) for v in (1, 2)}; NBEAD = 10000
else:
    NEW = {}
    for m in range(1, 5):
        for v in (1, 2):
            f = f"data/cool_N1000_m{m}_v{v}.dat"
            if os.path.exists(f) and os.path.exists(f"data/glass_N1000_m{m}_v{v}.data"): NEW[(m, v)] = np.loadtxt(f, ndmin=2)
    NBEAD = 64000
MN = sorted({m for m, v in NEW if (m, 1) in NEW and (m, 2) in NEW})
say("Phase 37: bulk Tg, N = 1000 vs N = 50 (Phase 29)" + ("   [STANDIN]" if STANDIN else ""))
say(f"runs: N = 1000 {len(NEW)}/8 ({len(MN)} melts with both seeds); N = 50 32 (16 melts)")

def melt_means(D, melts, ob, mn):
    return np.array([np.mean([METHODS[mn](D[(m, v)][:, 1], D[(m, v)][:, COL[ob]]) for v in (1, 2)]) for m in melts])

rho = lambda d, n: n / np.interp(0.79, np.sort(d[:, 1]), d[np.argsort(d[:, 1]), 4])
rn = np.array([np.mean([rho(NEW[(m, v)], NBEAD) for v in (1, 2)]) for m in MN]); ro = np.array([np.mean([rho(REF[(m, v)], 10000) for v in (1, 2)]) for m in range(1, 17)])
say(f"\ndensity at T = 0.79: N = 1000 {rn.mean():.4f} ± {rn.std(ddof=1) / np.sqrt(len(rn)):.4f}, N = 50 {ro.mean():.4f}; "
    f"difference {100 * (rn.mean() / ro.mean() - 1):+.2f} %")

RES = {}
for ob in ("X", "E"):
    say(f"\n-- {NAME[ob]} Tg --")
    for mn in METHODS:
        a, b = melt_means(NEW, MN, ob, mn), melt_means(REF, range(1, 17), ob, mn)
        d = welch(a, b) if len(a) > 1 else (a.mean() - b.mean(), np.nan, np.nan)
        RES[(ob, mn)] = d
        say(f"   {mn:24s}: N1000 {a.mean():.4f} (sd {a.std(ddof=1) if len(a) > 1 else np.nan:.4f}, n {len(a)})  N50 {b.mean():.4f}  "
            f"diff {d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}]")
    Cn = np.array([curve(NEW[(m, v)], COL[ob], ob) for m in MN for v in (1, 2)]); Co = np.array([curve(d, COL[ob], ob) for d in REF.values()])
    tn, to = hinge_pooled(Cn.mean(0)[None])[0], hinge_pooled(Co.mean(0)[None])[0]
    bn = hinge_pooled(Cn[rng.integers(0, len(Cn), (NB, len(Cn)))].mean(1)); bo = hinge_pooled(Co[rng.integers(0, len(Co), (NB, len(Co)))].mean(1))
    lo, hi = pci(bn - bo); RES[(ob, "pooled")] = (tn - to, lo, hi)
    say(f"   pooled curves: N1000 {tn:.3f}, N50 {to:.3f}, diff {tn - to:+.3f} [{lo:+.3f}, {hi:+.3f}]")
    signs = [np.sign(RES[(ob, mn)][0]) for mn in METHODS]
    say(f"   sign rule over 5 methods: {'all same sign' if len(set(signs)) == 1 else 'mixed'} ({', '.join(f'{RES[(ob, mn)][0]:+.4f}' for mn in METHODS)})")

if not STANDIN and len(MN) == 4:
    say("\n== Grading (bulk predictions) ==")
    for i, ob in enumerate(("X", "E")):
        d = RES[(ob, BASE)]
        say(f"P{2 + i}. {NAME[ob]} Tg N1000 − N50 within [−0.008, +0.008] (baseline hinge, melt means): {d[0]:+.4f} [{d[1]:+.4f}, {d[2]:+.4f}] -> {'PASS' if abs(d[0]) <= 0.008 else 'FAIL'}")
    dr = rn.mean() / ro.mean() - 1
    say(f"P4. density at 0.79 higher by 0 to +0.5 % (fewer chain ends): {100 * dr:+.2f} % -> {'PASS' if 0 <= dr <= 0.005 else 'FAIL'}")
open("logs/tg37_standin.out" if STANDIN else "logs/tg37.out", "w").write("\n".join(LOG) + "\n")
