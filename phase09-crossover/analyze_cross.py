"""Phase 9: at what adsorption strength does a film on the rough substrate get Tg > bulk?

h = 10 films, rough FCC substrate, q = 1e-3, hinge fit of h_eff(T), T <= 0.8 (as Phases 3/6/8).
Data: this folder (eps_ps = 1.0-2.0, seeds 1-6; 0.235/0.78 seeds 4-6) + ../phase08-rough (0.235/0.78 seeds 1-3).
x axis: the measured adsorption energy per area near T = 1 (column 6, first 5 windows), so the
smooth-wall points of Phase 6 (same quantity) can be placed on the same axis.
Crossover: linear fit of dTg vs |E_ad| through the rough points, solved for dTg = 0.
Outputs: table, cross_summary.csv, figures/crossover.png
"""
import glob
import re
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt

FIT_TMAX = 0.8
TB_GRID = np.linspace(0.25, 0.70, 451)
H = 10
P3, P6 = "../phase03-films/data/", "../phase06-supported/data/"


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


def tg_ead(f, per_area):
    d = np.loadtxt(f, comments="#")
    if d.ndim == 1 or len(d) < 70:
        return None
    sel = d[:, 1] <= FIT_TMAX
    e = d[:5, 5].mean() if per_area else (d[:5, 5] / d[:5, 3]).mean()
    return hinge_fit(d[sel, 1], d[sel, 2]), e


def summarize(vals):
    tg = np.array([v[0] for v in vals]); ea = np.array([v[1] for v in vals])
    se = tg.std(ddof=1) / np.sqrt(len(tg)) if len(tg) > 1 else 0.0
    return tg.mean(), se, len(tg), ea.mean(), tg


bulk = []
for f in glob.glob(P3 + "cool_bulkuni_s*.dat"):
    d = np.loadtxt(f, comments="#")
    sel = d[:, 1] <= FIT_TMAX
    bulk.append(hinge_fit(d[sel, 1], d[sel, 2]))
tg_b, tg_b_se = np.mean(bulk), np.std(bulk, ddof=1) / np.sqrt(len(bulk))
free = [hinge_fit(*(lambda d: (d[d[:, 1] <= FIT_TMAX, 1], d[d[:, 1] <= FIT_TMAX, 2]))(np.loadtxt(f)))
        for f in glob.glob(P3 + f"cool_h{H}_s[0-9].dat")]
print(f"Bulk (fixed area): {tg_b:.3f} ± {tg_b_se:.3f}    free-standing h={H}: {np.mean(free):.3f}"
      f" (dTg {np.mean(free) - tg_b:+.3f})")

rough = defaultdict(list)
for f in glob.glob(f"data/cool_h{H}_s*_e*_r1e-3.dat") + glob.glob(f"../phase08-rough/data/cool_h{H}_s*_e*_r1e-3.dat"):
    e = float(re.search(r"_e([\d.]+)_r", f).group(1))
    r = tg_ead(f, per_area=True)
    if r:
        rough[e].append(r)
smooth = defaultdict(list)
for f in glob.glob(P6 + f"cool_h{H}_s*_e*_r1e-3.dat"):
    e = float(re.search(r"_e([\d.]+)_r", f).group(1))
    r = tg_ead(f, per_area=False)
    if r:
        smooth[e].append(r)
if not rough:
    raise SystemExit("No finished rough-substrate runs yet.")

rows = []
print(f"\n{'substrate':>18} {'E_ad/area':>9} {'n':>2} {'Tg':>7} {'sem':>6} {'dTg':>7}   seeds")
for kind, grp in (("smooth", smooth), ("rough", rough)):
    for e in sorted(grp):
        tg, se, n, ea, v = summarize(grp[e])
        lab = f"{kind} eps={e}"
        print(f"{lab:>18} {ea:9.3f} {n:2d} {tg:7.3f} {se:6.3f} {tg - tg_b:+7.3f}   " + " ".join(f"{x:.3f}" for x in v))
        rows.append((kind, e, ea, n, tg, se, tg - tg_b))
with open("cross_summary.csv", "w") as out:
    out.write("substrate,eps,E_ad_per_area_T1,n,Tg,sem,dTg\n")
    for r in rows:
        out.write(f"{r[0]},{r[1]},{r[2]:.4f},{r[3]},{r[4]:.4f},{r[5]:.4f},{r[6]:.4f}\n")

R = np.array([r[2:] for r in rows if r[0] == "rough"], float)       # ea, n, tg, se, dtg
x_cross = None
if len(R) >= 3:
    w = 1 / np.maximum(R[:, 3], 3e-3) ** 2
    k, c0 = np.polyfit(-R[:, 0], R[:, 4], 1, w=np.sqrt(w))
    x_cross = -c0 / k if k > 0 else None
    print(f"\nLinear fit (rough): dTg = {c0:+.4f} + {k:.4f} |E_ad|", end="")
    print(f"  -> dTg = 0 at |E_ad| = {x_cross:.2f} per sigma^2" if x_cross and x_cross > 0 else
          "  -> no crossing (slope <= 0)")
    if x_cross and x_cross > (-R[:, 0]).max():
        print("   (extrapolated beyond the strongest substrate simulated)")

fig, ax = plt.subplots(figsize=(7, 5))
ax.axhline(0, color="tab:red", lw=1, label="bulk (fixed area)")
ax.axhspan(-tg_b_se, tg_b_se, color="tab:red", alpha=0.15)
ax.axhline(np.mean(free) - tg_b, color="k", ls="--", lw=1, label=f"free-standing h ≈ {H}")
for kind, mk, c in (("smooth", "o", "tab:gray"), ("rough", "D", "tab:green")):
    S = [r for r in rows if r[0] == kind]
    if S:
        ax.errorbar([-r[2] for r in S], [r[6] for r in S], yerr=[r[5] for r in S], fmt=mk, color=c,
                    capsize=3, label=f"{kind} substrate", mfc="none" if kind == "smooth" else c)
if x_cross and len(R) >= 3:
    xx = np.linspace(0, max(x_cross, (-R[:, 0]).max()) * 1.05, 50)
    ax.plot(xx, c0 + k * xx, ":", color="tab:green", label=f"fit: crossing at |E_ad| = {x_cross:.2f}")
ax.set_xlabel("adsorption energy per area at T = 1, |E_ad| (ε/σ²)")
ax.set_ylabel("ΔTg = Tg_film − Tg_bulk")
ax.set_title(f"When does the substrate win? (h ≈ {H}σ, q = 1e-3)")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig("figures/crossover.png", dpi=200)
print("\nSaved figures/crossover.png and cross_summary.csv")
