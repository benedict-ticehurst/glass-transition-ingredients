"""Phase 17: film Tg vs thickness and adsorption strength on the rough substrate, vs free-standing and bulk.

All Tg refitted here with one hinge (grid 0.25-0.75, T <= 0.8) of column 2 (h_eff, or Lz for bulk) vs column 1 (T).
Sources (q = 1e-3, same seeds 1-6 = films equil_h<H>_s<s> from ../phase03-films):
  free:  h6/h8/h10 ../phase03-films/data/cool_h<H>_s<s>.dat ; h20 ../phase13-local-volume/data/cool_free_h20_s<s>_r1e-3.dat
  rough: h6/h8 here (h6 eps 0.78 seeds 1-3: ../phase08-rough) ; h10 ../phase09-crossover (eps 0.78 seeds 1-3: ../phase08-rough)
         h20: eps 0.78 ../phase13-local-volume (cool_rough_...), eps 1.3/2.0 ../phase16-strong
  bulk (fixed area): ../phase03-films/data/cool_bulkuni_s*.dat
Usage: python thin.py
"""
import glob
import os

import numpy as np
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.abspath(__file__)))
TB_GRID = np.linspace(0.25, 0.75, 501)
SEEDS = [1, 2, 3, 4, 5, 6]
HS = [6, 8, 10, 20]
EPS = ["0.78", "1.3", "2.0"]
P3, P8, P9, P13, P16 = (f"../{d}/data" for d in ("phase03-films", "phase08-rough", "phase09-crossover", "phase13-local-volume", "phase16-strong"))


def hinge(T, y):
    best = (np.inf, None)
    for Tb in TB_GRID:
        x = T - Tb
        A = np.column_stack([np.ones_like(T), x, np.maximum(x, 0)])
        c = np.linalg.lstsq(A, y, rcond=None)[0]
        s = np.sum((A @ c - y) ** 2)
        if s < best[0]:
            best = (s, Tb)
    return best[1]


def tg(path):
    d = np.loadtxt(path, comments="#", ndmin=2)
    sel = d[:, 1] <= 0.8
    return hinge(d[sel, 1], d[sel, 2]), np.interp(0.44, d[::-1, 1], d[::-1, 2])


def path(h, sysn, s):
    if sysn == "free":
        return f"{P13}/cool_free_h20_s{s}_r1e-3.dat" if h == 20 else f"{P3}/cool_h{h}_s{s}.dat"
    e = sysn
    if h == 20:
        return f"{P13}/cool_rough_h20_s{s}_e0.78_r1e-3.dat" if e == "0.78" else f"{P16}/cool_rough_h20_s{s}_e{e}_r1e-3.dat"
    if e == "0.78" and s <= 3 and h in (6, 10):
        return f"{P8}/cool_h{h}_s{s}_e0.78_r1e-3.dat"
    if h == 10:
        return f"{P9}/cool_h10_s{s}_e{e}_r1e-3.dat"
    return f"data/cool_h{h}_s{s}_e{e}_r1e-3.dat"


def finished(p):
    g = p.replace("/cool_", "/glass_").replace(".dat", ".data")
    return os.path.exists(p) and (os.path.exists(g) or "phase03-films" in p and os.path.exists(g.replace("glass_h", "glass_h")))


bulk = [tg(f)[0] for f in sorted(glob.glob(f"{P3}/cool_bulkuni_s*.dat"))]
TB, TBe = np.mean(bulk), np.std(bulk, ddof=1) / np.sqrt(len(bulk))
R, HG = {}, {}
for h in HS:
    for sysn in ["free"] + EPS:
        for s in SEEDS:
            p = path(h, sysn, s)
            if finished(p):
                R[(h, sysn, s)], HG[(h, sysn, s)] = tg(p)


def fmt(d):
    d = np.asarray(d, float)
    if len(d) == 0:
        return "—"
    e = d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else np.nan
    return f"{d.mean():+.4f}±{e:.4f} ({int(np.sum(d > 0))}/{len(d)}+)"


def ms(v):
    v = np.asarray(v, float)
    return (f"{v.mean():.4f}±{v.std(ddof=1) / np.sqrt(len(v)):.4f} (n={len(v)})" if len(v) > 1 else "—")


def paired(h, a, b):
    return np.array([R[(h, a, s)] - R[(h, b, s)] for s in SEEDS if (h, a, s) in R and (h, b, s) in R])


print(f"fixed-area bulk Tg = {TB:.4f} ± {TBe:.4f} ({len(bulk)} seeds)\n")
print(f"{'h':>4} {'h_eff(0.44)':>11} " + " ".join(f"{('free' if x == 'free' else 'rough ε ' + x):>24}" for x in ["free"] + EPS))
for h in HS:
    he = np.mean([HG[k] for k in HG if k[0] == h and k[1] == "free"] or [np.nan])
    print(f"{h:>4} {he:11.2f} " + " ".join(f"{ms([R[k] for k in R if k[:2] == (h, x)]):>24}" for x in ["free"] + EPS))
print("\nFilm Tg minus fixed-area bulk (seed mean):")
for h in HS:
    print(f"  h{h:<3} " + "  ".join(f"{x}: {np.mean([R[k] for k in R if k[:2] == (h, x)] or [np.nan]) - TB:+.4f}" for x in ["free"] + EPS))
print("\nPaired by seed (same film):")
for h in HS:
    print(f"  h{h:<3} ε2.0−ε0.78 {fmt(paired(h, '2.0', '0.78')):>24}   ε2.0−ε1.3 {fmt(paired(h, '2.0', '1.3')):>24}   "
          f"ε2.0−free {fmt(paired(h, '2.0', 'free')):>24}   ε0.78−free {fmt(paired(h, '0.78', 'free')):>24}")

rows = []
with open("thin_summary.csv", "w") as f:
    f.write("h,system,Tg,sem,n,Tg_minus_bulk\n")
    for h in HS:
        for x in ["free"] + EPS:
            v = np.array([R[k] for k in R if k[:2] == (h, x)])
            if len(v) > 1:
                f.write(f"{h},{x},{v.mean():.4f},{v.std(ddof=1) / np.sqrt(len(v)):.4f},{len(v)},{v.mean() - TB:+.4f}\n")

print("\nGrading (README, Phase 17):")
full = lambda h, x: sum(1 for k in R if k[:2] == (h, x)) >= 5
if all(full(h, x) for h in (6, 8) for x in EPS):
    worst = max((np.mean([R[k] for k in R if k[:2] == (h, x)]) - TB, h, x) for h in HS for x in EPS if full(h, x))
    print(f"  1. highest film Tg − bulk: {worst[0]:+.4f} (h{worst[1]}, ε {worst[2]}) -> " + ("PASS" if worst[0] <= 0.01 else "FAIL"))
    d6, d10 = paired(6, "2.0", "0.78"), paired(10, "2.0", "0.78")
    ok = d6.mean() >= 0.015 and np.sum(d6 > 0) >= 5 and d6.mean() > d10.mean()
    print(f"  2. ε2.0−ε0.78: h6 {fmt(d6)} vs h10 {fmt(d10)} -> " + ("PASS" if ok else "FAIL"))
    g = {h: paired(h, "2.0", "free").mean() for h in HS}
    ok = g[6] > g[8] > g[10] > g[20]
    print("  3. ε2.0 − free gap: " + ", ".join(f"h{h} {v:+.4f}" for h, v in g.items()) + " -> " + ("PASS" if ok else "FAIL"))
    d = paired(6, "2.0", "1.3")
    print(f"  4. h6 ε2.0 − ε1.3: {fmt(d)} -> " + ("PASS" if abs(d.mean()) < 0.01 else "FAIL"))

fig, ax = plt.subplots(figsize=(6.5, 4.5))
cols = {"free": "k", "0.78": "tab:green", "1.3": "tab:orange", "2.0": "tab:red"}
for i, x in enumerate(["free"] + EPS):
    hh, m, e = [], [], []
    for h in HS:
        v = np.array([R[k] for k in R if k[:2] == (h, x)])
        if len(v) > 1:
            he = np.mean([HG[k] for k in HG if k[:2] == (h, x)])
            hh.append(he); m.append(v.mean()); e.append(v.std(ddof=1) / np.sqrt(len(v)))
    ax.errorbar(np.array(hh) * (1 + 0.01 * i), m, yerr=e, fmt="o-", color=cols[x], capsize=3,
                label="free-standing" if x == "free" else f"rough substrate ε {x}")
ax.axhspan(TB - TBe, TB + TBe, color="tab:red", alpha=0.15); ax.axhline(TB, color="tab:red", lw=0.8, label="bulk (fixed area)")
ax.set_xlabel("film thickness h_eff at T = 0.44 (σ)"); ax.set_ylabel("film Tg"); ax.legend(fontsize=8)
ax.set_title("film Tg vs thickness: free vs rough substrate")
fig.tight_layout(); os.makedirs("figures", exist_ok=True); fig.savefig("figures/thin.png", dpi=200)
print("\nSaved figures/thin.png and thin_summary.csv")
