"""Phase 5: does the film Tg reduction depend on cooling rate?

Tg from the same hinge fit (T <= 0.8) of a length vs T for every run:
  films: h_eff(T)        bulk control (fixed area): Lz(T)
q = 1e-3 data come from ../phase03-films, other rates from data/ here.

Outputs: table of Tg(h, q) and dTg = Tg_film - Tg_bulk(q), figures/rate.png
"""
import glob
import re
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt

FIT_TMAX = 0.8
TB_GRID = np.linspace(0.25, 0.70, 451)


def hinge_fit(T, y):
    best = None
    for Tb in TB_GRID:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        sse = np.sum((A @ coef - y) ** 2)
        if best is None or sse < best[0]:
            best = (sse, Tb)
    return best[1]


def tg_of(f):
    d = np.loadtxt(f, comments="#")
    if d.ndim == 1 or len(d) < 70:
        return None
    sel = d[:, 1] <= FIT_TMAX
    return hinge_fit(d[sel, 1], d[sel, 2])


tg = defaultdict(list)       # (system, rate) -> list of Tg ; system = 'bulk' or h (int)
for f in glob.glob("data/cool_*_r*.dat"):
    m = re.search(r"cool_(h(\d+)|bulkuni)_s(\d+)_r(.+)\.dat", f)
    sysname = "bulk" if m.group(1) == "bulkuni" else int(m.group(2))
    t = tg_of(f)
    if t is not None:
        tg[(sysname, float(m.group(4)))].append(t)
for f in glob.glob("../phase03-films/data/cool_h*_s*.dat"):
    h = int(re.search(r"cool_h(\d+)_", f).group(1))
    t = tg_of(f)
    if t is not None:
        tg[(h, 1e-3)].append(t)
for f in glob.glob("../phase03-films/data/cool_bulkuni_s*.dat"):
    t = tg_of(f)
    if t is not None:
        tg[("bulk", 1e-3)].append(t)

stats = {k: (np.mean(v), np.std(v, ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0, len(v))
         for k, v in tg.items()}
rates = sorted({r for _, r in stats})
systems = ["bulk"] + sorted({s for s, _ in stats if s != "bulk"})

print(f"{'system':>7} " + " ".join(f"{'q=' + format(r, 'g'):>18}" for r in rates))
for s in systems:
    cells = []
    for r in rates:
        if (s, r) in stats:
            m, e, n = stats[(s, r)]
            cells.append(f"{m:.3f}±{e:.3f} (n={n})")
        else:
            cells.append("-")
    print(f"{str(s):>7} " + " ".join(f"{c:>18}" for c in cells))

print("\ndTg = Tg_film - Tg_bulk(q)  (both at fixed area)")
print(f"{'h':>7} " + " ".join(f"{'q=' + format(r, 'g'):>16}" for r in rates))
dtg = {}
for s in systems[1:]:
    cells = []
    for r in rates:
        if (s, r) in stats and ("bulk", r) in stats:
            m, e, _ = stats[(s, r)]
            mb, eb, _ = stats[("bulk", r)]
            dtg[(s, r)] = (m - mb, np.hypot(e, eb))
            cells.append(f"{m - mb:+.3f}±{np.hypot(e, eb):.3f}")
        else:
            cells.append("-")
    print(f"{s:>7} " + " ".join(f"{c:>16}" for c in cells))

# slope dTg/dlog10(q) per system
print("\nRate sensitivity dTg/dlog10(q):")
for s in systems:
    rs = [r for r in rates if (s, r) in stats]
    if len(rs) >= 2:
        y = [stats[(s, r)][0] for r in rs]
        k = np.polyfit(np.log10(rs), y, 1)[0]
        print(f"  {str(s):>5}: {k:+.4f} per decade  ({len(rs)} rates)")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
cols = dict(zip(systems, ["k"] + list(plt.cm.viridis(np.linspace(0, 0.85, len(systems) - 1)))))
for s in systems:
    rs = [r for r in rates if (s, r) in stats]
    ax1.errorbar(rs, [stats[(s, r)][0] for r in rs], yerr=[stats[(s, r)][1] for r in rs],
                 fmt="o-", capsize=3, color=cols[s],
                 label="bulk (fixed area)" if s == "bulk" else f"film h≈{s}")
ax1.set_xscale("log")
ax1.set_xlabel("cooling rate q")
ax1.set_ylabel("Tg")
ax1.set_title("Tg vs cooling rate")
ax1.legend(fontsize=8)

rc = dict(zip(rates, plt.cm.plasma(np.linspace(0, 0.8, len(rates)))))
for r in rates:
    hs = [s for s in systems[1:] if (s, r) in dtg]
    ax2.errorbar(hs, [dtg[(s, r)][0] for s in hs], yerr=[dtg[(s, r)][1] for s in hs],
                 fmt="o-", capsize=3, color=rc[r], label=f"q = {r:g}")
ax2.axhline(0, color="gray", lw=0.8)
ax2.set_xlabel("nominal film thickness h (σ)")
ax2.set_ylabel("ΔTg = Tg_film − Tg_bulk")
ax2.set_title("Is the Tg reduction rate dependent?")
ax2.legend(fontsize=8)
fig.tight_layout()
fig.savefig("figures/rate.png", dpi=200)
print("\nSaved figures/rate.png")
