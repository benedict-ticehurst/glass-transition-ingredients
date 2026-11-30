"""Post hoc (not pre-registered): do the 6 melts flagged DRIFTING by msid_check (|drift| > 1 chain-error) give a
different bulk Tg from the 10 that pass? Also the mean drift in error units. Usage: python posthoc_drift.py"""
import re, numpy as np
from scipy import stats
from scipy import stats
import numpy as np
def hinge(T, y, lo=0.25, hi=0.75, tmax=0.8, step=0.001):
    m = T <= tmax; T, y = T[m], y[m]; best = (np.inf, None)
    for Tb in np.arange(lo, hi + 1e-9, step):
        x = T - Tb; A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        c = np.linalg.lstsq(A, y, rcond=None)[0]; r = ((A @ c - y) ** 2).sum()
        if r < best[0]: best = (r, Tb)
    return best[1]
rows = [l.split() for l in open("logs/msid_check.out") if re.match(r"m\d+ ", l)]
drift = {int(r[0][1:]): float(r[4]) for r in rows}; bad = {int(r[0][1:]) for r in rows if r[-1] == "DRIFTING"}
TG = {}
for m in range(1, 17):
    for ob, c in (("X", 2), ("E", 5)):
        TG[(ob, m)] = np.mean([hinge(d[:, 1], d[:, c]) for d in (np.loadtxt(f"data/cool_m{m}_v{v}.dat") for v in (1, 2))])
dv = np.array(list(drift.values()))
print(f"drift/err: mean {dv.mean():+.2f} ± {dv.std(ddof=1)/np.sqrt(len(dv)):.2f} (n 16); expected fails at 1σ with no drift ≈ 5.1 of 16; observed {len(bad)}")
for ob in ("X", "E"):
    a = np.array([TG[(ob, m)] for m in bad]); b = np.array([TG[(ob, m)] for m in range(1, 17) if m not in bad])
    r = stats.pearsonr([drift[m] for m in range(1, 17)], [TG[(ob, m)] for m in range(1, 17)])
    print(f"{'volume' if ob == 'X' else 'energy'}: drifting {a.mean():.4f} (n {len(a)})  ok {b.mean():.4f} (n {len(b)})  diff {a.mean()-b.mean():+.4f}"
          f"  t-test p {stats.ttest_ind(a, b, equal_var=False).pvalue:.2f}   corr(drift, Tg) r {r[0]:+.2f} p {r[1]:.2f}")
