"""How much does Tg depend on the analysis choices?

1. Hinge (two-line) fit with different upper fit limits FIT_TMAX.
2. Hyperbolic fit (as in Hsu & Kremer, J. Chem. Phys. 2023; Patrone et al. 2016):
       rho(T) = c - a (T - T0) - b H(T),
       H = (T - T0)/2 + sqrt((T - T0)^2 / 4 + exp(f))
   A smooth curve that becomes two straight lines far from T0; Tg = T0.

Output: table of mean Tg per N for each method + figures/sensitivity.png
"""
import glob
import re
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

TB_GRID = np.linspace(0.25, 0.70, 451)


def hinge_fit(T, rho):
    """Same two-line fit as analyze_tg.py."""
    best = None
    for Tb in TB_GRID:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        coef = np.linalg.lstsq(A, rho, rcond=None)[0]
        sse = np.sum((A @ coef - rho) ** 2)
        if best is None or sse < best[0]:
            best = (sse, Tb, coef)
    return best[1], best[2]


TMAX_LIST = [0.6, 0.7, 0.8, 0.9, 1.0]
RATE = "1e-3"


def hyperbola(T, c, a, b, T0, f):
    x = T - T0
    return c - a * x - b * (x / 2 + np.sqrt(x * x / 4 + np.exp(f)))


def hyper_fit(T, rho):
    p0 = [rho[np.argmin(abs(T - 0.44))], 0.15, 0.15, 0.44, -6]
    p, _ = curve_fit(hyperbola, T, rho, p0=p0, maxfev=20000)
    return p[3]


runs = defaultdict(list)
for f in sorted(glob.glob(f"data/cool_N*_r{RATE}_s*.dat")):
    N = int(re.search(r"cool_N(\d+)_", f).group(1))
    d = np.loadtxt(f, comments="#")
    if d.ndim == 2 and len(d) >= 70:
        runs[N].append(d[:, 1:3])
Ns = sorted(runs)

methods = {f"hinge T<={t}": t for t in TMAX_LIST}
methods["hyperbola (all T)"] = None
res = {m: {} for m in methods}           # method -> N -> (mean, sem, n)
for m, tmax in methods.items():
    for N in Ns:
        tgs = []
        for d in runs[N]:
            T, rho = d[:, 0], d[:, 1]
            if tmax is None:
                tgs.append(hyper_fit(T, rho))
            else:
                sel = T <= tmax
                tgs.append(hinge_fit(T[sel], rho[sel])[0])
        tgs = np.array(tgs)
        res[m][N] = (tgs.mean(), tgs.std(ddof=1) / np.sqrt(len(tgs)), len(tgs))

hdr = "".join(f"{'N=' + str(N):>16}" for N in Ns)
print(f"{'method':<20}{hdr}{'Tg_inf':>9}{'K':>8}")
fig, ax = plt.subplots(figsize=(6.5, 4.5))
for m in methods:
    tg = np.array([res[m][N][0] for N in Ns])
    se = np.array([res[m][N][1] for N in Ns])
    k, tinf = np.polyfit(1 / np.array(Ns), tg, 1)
    cells = "".join(f"{t:9.3f} ±{e:.3f}" for t, e in zip(tg, se))
    print(f"{m:<20}{cells}{tinf:9.3f}{-k:8.3f}")
    ax.errorbar(1 / np.array(Ns), tg, yerr=se, fmt="o-", ms=4, capsize=2, label=m)

all_tg = np.array([[res[m][N][0] for N in Ns] for m in methods])
spread = all_tg.max(axis=0) - all_tg.min(axis=0)
print("\nSpread between methods (max - min):",
      ", ".join(f"N={N}: {s:.3f}" for N, s in zip(Ns, spread)))
print("Seeds per N:", ", ".join(f"N={N}: {res['hinge T<=0.8'][N][2]}" for N in Ns))

ax.set_xlabel("1 / N")
ax.set_ylabel("Tg (LJ)")
ax.set_title(f"Tg vs analysis method (q = {RATE})")
ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig("figures/sensitivity.png", dpi=200)
print("Saved figures/sensitivity.png")
