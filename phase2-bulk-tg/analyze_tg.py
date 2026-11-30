"""Phase 2: bulk Tg vs chain length, and a Flory-Fox fit Tg(N) = Tg_inf - K/N.

Reads data/cool_N<N>_r<rate>_s<seed>.dat (columns: step, T, density).
Tg per run from the hinge fit used in projects 02 and 05.
"""
import glob
import re
from collections import defaultdict
import numpy as np
import matplotlib.pyplot as plt

FIT_TMAX = 0.8
TB_GRID = np.linspace(0.25, 0.70, 451)


def hinge_fit(T, rho):
    best = None
    for Tb in TB_GRID:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        coef = np.linalg.lstsq(A, rho, rcond=None)[0]
        sse = np.sum((A @ coef - rho) ** 2)
        if best is None or sse < best[0]:
            best = (sse, Tb, coef)
    return best[1], best[2]


runs = defaultdict(list)        # (N, rate) -> [(seed, T, rho)]
for f in sorted(glob.glob("data/cool_N*_r*_s*.dat")):
    m = re.search(r"cool_N(\d+)_r(.+)_s(\d+)\.dat", f)
    N, rate, seed = int(m.group(1)), float(m.group(2)), m.group(3)
    d = np.loadtxt(f, comments="#")
    if d.ndim == 1 or len(d) < 70:
        print(f"skip {f}: unfinished")
        continue
    runs[(N, rate)].append((seed, d[:, 1], d[:, 2]))
if not runs:
    raise SystemExit("No finished runs. Run ./run_cool.sh first.")

rows, summary = [], defaultdict(dict)
for (N, rate), reps in sorted(runs.items()):
    tgs = []
    for seed, T, rho in reps:
        sel = T <= FIT_TMAX
        tg, _ = hinge_fit(T[sel], rho[sel])
        tgs.append(tg)
        rows.append((N, rate, seed, tg))
    tgs = np.array(tgs)
    sem = tgs.std(ddof=1) / np.sqrt(len(tgs)) if len(tgs) > 1 else 0.0
    summary[rate][N] = (tgs.mean(), sem, len(tgs))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
rate0 = sorted(summary)[0]
Ns = sorted({N for N, _ in runs})
colors = dict(zip(Ns, plt.cm.viridis(np.linspace(0, 0.85, len(Ns)))))
for (N, rate), reps in sorted(runs.items()):
    if rate != rate0:
        continue
    for i, (seed, T, rho) in enumerate(reps):
        ax1.plot(T, rho, color=colors[N], lw=1, alpha=0.7,
                 label=f"N = {N}  (Tg = {summary[rate][N][0]:.3f})" if i == 0 else None)
ax1.set_xlabel("Temperature (LJ)")
ax1.set_ylabel("Density (LJ)")
ax1.set_title(f"Cooling curves, P = 0, q = {rate0:g}")
ax1.legend(fontsize=8)

print(f"{'rate':>8} {'N':>4} {'n':>2} {'Tg':>7} {'sem':>6}")
for rate in sorted(summary):
    N_arr = np.array(sorted(summary[rate]))
    tg = np.array([summary[rate][n][0] for n in N_arr])
    se = np.array([summary[rate][n][1] for n in N_arr])
    for n, t, e in zip(N_arr, tg, se):
        print(f"{rate:8g} {n:4d} {summary[rate][n][2]:2d} {t:7.3f} {e:6.3f}")
    ax2.errorbar(1 / N_arr, tg, yerr=se, fmt="o", capsize=3, label=f"q = {rate:g}")
    if len(N_arr) >= 2:
        slope, Tinf = np.polyfit(1 / N_arr, tg, 1, w=1 / np.maximum(se, 1e-3))
        x = np.linspace(0, 1 / N_arr.min() * 1.1, 50)
        ax2.plot(x, Tinf + slope * x, "--", color="gray")
        print(f"   Flory-Fox (q = {rate:g}): Tg_inf = {Tinf:.3f}, K = {-slope:.3f}")
ax2.set_xlabel("1 / N")
ax2.set_ylabel("Tg (LJ)")
ax2.set_title("Flory-Fox: Tg = Tg_inf - K/N")
ax2.set_xlim(left=0)
ax2.legend(fontsize=8)
fig.tight_layout()
fig.savefig("figures/tg_vs_N.png", dpi=200)

with open("tg_vs_N.csv", "w") as out:
    out.write("N,rate,seed,Tg\n")
    for r in rows:
        out.write(f"{r[0]},{r[1]:g},{r[2]},{r[3]:.4f}\n")
print("Saved figures/tg_vs_N.png and tg_vs_N.csv")
